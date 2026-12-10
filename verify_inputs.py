"""Verify staged official inputs without running a statistical model."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

def digest(input_file, domain):
    data=input_file.read_bytes()
    if domain=="ASCII LF text":
        data=input_file.read_text(encoding="utf-8-sig").rstrip("\n").encode()
    elif domain=="sorted JSON array":
        data=json.dumps(sorted(json.loads(data)),separators=(",",":")).encode()
    elif domain=="gzip decoded CSV cells":
        with gzip.open(input_file,"rt",encoding="utf-8-sig",newline="") as f:
            data=json.dumps(list(csv.reader(f,delimiter="\t")),separators=(",",":")).encode()
    elif domain!="Bytes":
        raise ValueError("Unrecognized hash domain")
    return hashlib.sha256(data).hexdigest()

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--mode",choices=("clinical","full"),default="full")
    args=parser.parse_args()
    source=Path(__file__).resolve().parent/"schema/input_manifest.tsv"
    ok=True
    with source.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            if row["Mode"]=="full" and args.mode=="clinical":
                continue
            path=args.inputs/row["File"]
            actual=digest(path,row["Hash_domain"]) if path.is_file() else ""
            state="PASS" if actual==row["Verification_SHA256"] else "DIFFERENT VERSION" if actual else "MISSING"
            ok=ok and state=="PASS"
            print(f'{row["File"]}\t{state}')
    return 0 if ok else 1

if __name__=="__main__":
    raise SystemExit(main())

