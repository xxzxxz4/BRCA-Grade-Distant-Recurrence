#!/usr/bin/env python3
"""Rebuild the frozen analysis in a fresh, private output directory."""
import argparse
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

code = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--inputs", type=Path, required=True, help="Directory containing the files named in schema/input_manifest.tsv")
parser.add_argument("--out", type=Path, required=True, help="New output directory, separate from the source and manuscript")
parser.add_argument("--mode", choices=("clinical", "full"), default="full")
parser.add_argument("--rscript", default="Rscript")
parser.add_argument("--independent", action="store_true", help="Run the separate Python statistical implementations")
args = parser.parse_args()
out = args.out.resolve()
source = args.inputs.resolve()
if out.exists() or source in out.parents:
    parser.error("--out must be a new directory outside --inputs")
meta = out / "results/pilot_plus"
scan = out / "results/gate_d"
report = out / "results/gate_g"
for directory in (meta, scan, report):
    for rel in ("data/raw", "data/processed", "logs", "figures", "tables"):
        (directory / rel).mkdir(parents=True)
(out / "data/raw").mkdir(parents=True)

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(path, fields, records):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(fields)
        writer.writerows(records)

stamp = datetime.now(timezone.utc).isoformat()
checks = []
for row in read(code / "schema/input_manifest.tsv"):
    if row["Mode"] == "full" and args.mode == "clinical":
        continue
    p = source / row["File"]
    digest = hashlib.sha256(p.read_bytes()).hexdigest()
    # gzip header metadata and JSON whitespace can differ in independently recreated inputs.
    if row["Hash_domain"] == "ASCII LF text":
        digest = hashlib.sha256(p.read_text(encoding="utf-8-sig").rstrip("\n").encode()).hexdigest()
    elif row["Hash_domain"] == "gzip decoded CSV cells":
        import gzip
        with gzip.open(p, "rt", encoding="utf-8-sig", newline="") as f:
            matrix = json.dumps(list(csv.reader(f, delimiter="\t")), separators=(",", ":"))
        digest = hashlib.sha256(matrix.encode()).hexdigest()
    elif row["Hash_domain"] == "sorted JSON array":
        digest = hashlib.sha256(json.dumps(sorted(json.loads(p.read_text(encoding="utf-8-sig"))),
                                          separators=(",", ":")).encode()).hexdigest()
    if digest != row["Verification_SHA256"]:
        raise ValueError(f"Input fingerprint mismatch for {p}: {digest}")
    shutil.copyfile(p, out / row["Stage_path"])
    checks.append((stamp, row["File"], p.stat().st_size, digest, row["Hash_domain"]))

fields=("UTC", "File", "Bytes", "Verified_SHA256", "Hash_domain")
for folder,label in [(meta,"PREFIT"),(scan,"PREFIT"),(scan,"MOLECULAR_PREFIT"),(report,"FINAL_PREFIT")]:
    write(folder/"logs"/f"{label}_SHA256.tsv",fields,checks)

environment=os.environ.copy()
environment["PYTHONDONTWRITEBYTECODE"]="1"
environment["LC_ALL"]="C"
def launch(directory, filename):
    executable = [args.rscript, "--vanilla"] if filename.endswith(".R") else [sys.executable, "-B"]
    result = subprocess.run(executable + [str(code / "scripts" / filename)],
                            cwd=directory, env=environment, capture_output=True)
    (report/"logs"/f"{filename}.log").write_bytes(result.stdout + result.stderr)
    if result.returncode:
        print((result.stdout+result.stderr).decode(errors="replace"))
        raise SystemExit(result.returncode)
    print(f"{filename}: PASS", flush=True)
launch(meta,"prepare_metabric.R")
launch(meta,"metabric_models.R")
launch(meta,"metabric_aj.R")
launch(scan,"prepare_clinical.py")
launch(scan,"clinical_cox.R")
launch(scan,"clinical_aj.R")
if args.independent:
    launch(meta,"independent_audit.py")
    launch(scan,"independent_gate_d_audit.py")

if args.mode=="full":
    linked = {row["METABRIC.ID"] for row in read(out/"data/raw/Rueda_Supp_Table_6.txt")}
    cbio=set(json.loads((meta/"data/raw/METABRIC_CBIO_MRNA_SAMPLE_IDS.json").read_text(encoding="utf8")))
    eligible=[row["patient"] for row in read(meta/"data/processed/METABRIC_PATIENT_INPUT.tsv")]
    write(meta/"data/processed/MOLECULAR_COVERAGE_PATIENTS.tsv",
          ("Patient","Primary_mRNA_match"),[(pid,int(pid in linked and pid in cbio)) for pid in eligible])
    launch(scan,"molecular_models.R")
    if args.independent:
        launch(scan,"independent_molecular_audit.py")
launch(report,"finalize_statistics.R")

results=[]
for row in read(code/"schema/expected_results.tsv"):
    if row["Mode"]=="full" and args.mode!="full":
        continue
    values=[r for r in read(out/row["Output"]) if all(r[k]==v for k,v in json.loads(row["Row_match"]).items())]
    if len(values)!=1:
        raise ValueError(f"Non-unique or missing reference row: {row}")
    observed=float(values[0][row["Column"]])
    expected=float(row["Expected"])
    tolerance=float(row["Tolerance"])
    if not all(math.isfinite(value) for value in (observed, expected, tolerance)):
        raise ValueError(f"Non-finite numerical checkpoint: {row}: observed {observed}")
    if tolerance < 0:
        raise ValueError(f"Negative checkpoint tolerance: {row}")
    delta = abs(observed - expected)
    if delta > tolerance:
        raise ValueError(f"Reference mismatch: {row}: observed {observed}")
    results.append((row["Output"], row["Row_match"], row["Column"], expected, observed,
                    delta, "PASS"))
write(report/"logs/REPLAY_NUMERIC_COMPARISON.tsv",
      ("Output","Row_match","Column","Expected","Observed","Absolute_delta","Status"),results)
if args.mode=="full":
    launch(report,"clinical_tables.py")
    assert read(code/"schema/Table_1_aggregate.tsv")==read(report/"tables/Table_1.tsv")
    launch(report,"publication_figures.R")
print(f"Validated {len(results)} locked numerical values. Retain patient-level outputs privately.", flush=True)

