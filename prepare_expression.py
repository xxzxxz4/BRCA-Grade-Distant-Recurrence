"""Prepare the exact METABRIC RNA request in an isolated directory."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--inputs",type=Path,required=True)
parser.add_argument("--scratch",type=Path,required=True)
parser.add_argument("--rscript",default="Rscript")
parser.add_argument("--fetch",action="store_true",help="Make the documented public cBioPortal requests")
args=parser.parse_args()
scripts=Path(__file__).resolve().parent/"scripts"
scratch=args.scratch.resolve()
source=args.inputs.resolve()
if scratch.exists() or source in scratch.parents:
    parser.error("Specify a new --scratch directory outside --inputs")
meta=scratch/"results/pilot_plus"
scan=scratch/"results/gate_d"
for path in (scratch/"data/raw",meta/"data/raw",meta/"data/processed",meta/"logs",
             scan/"data/raw",scan/"logs"):
    path.mkdir(parents=True,exist_ok=True)
s5="Rueda_Supp_Table_5.txt"
s6="Rueda_Supp_Table_6.txt"
listname="METABRIC_CBIO_MRNA_SAMPLE_IDS.json"
hallmark="MSIGDB_HALLMARK_2025_1_ENTREZ_SELECTED.gmt"
for name,dst in ((s5,scratch/"data/raw"),(s6,scratch/"data/raw"),(listname,meta/"data/raw"),(hallmark,meta/"data/raw")):
    shutil.copyfile(source/name,dst/name)
with (meta/"logs/PREFIT_SHA256.tsv").open("w",encoding="utf8",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(["Path","SHA256"])
    w.writerow([s5,hashlib.sha256((source/s5).read_bytes()).hexdigest()])
subprocess.run([args.rscript,"--vanilla",str(scripts/"prepare_metabric.R")],cwd=meta,check=True)
def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

link={q["METABRIC.ID"] for q in read(scratch/"data/raw"/s6)}
cbio=set(json.loads((source/listname).read_text(encoding="utf-8-sig")))
people=[q["patient"] for q in read(meta/"data/processed/METABRIC_PATIENT_INPUT.tsv")]
eligible=[(key,int(key in link and key in cbio)) for key in people]
assert len(people)==787 and sum(ok for _,ok in eligible)==561
target=meta/"data/processed/MOLECULAR_COVERAGE_PATIENTS.tsv"
with target.open("w",encoding="utf8",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(["Patient","Primary_mRNA_match"])
    w.writerows(eligible)
print("Prepared the request for 561 RNA-linked patients.",flush=True)
if args.fetch:
    subprocess.run([sys.executable,str(scripts/"fetch_metabric_expression.py")],cwd=scan,check=True)
    print(scan/"data/raw/METABRIC_SELECTED_ENTREZ_LOG2.tsv.gz")

