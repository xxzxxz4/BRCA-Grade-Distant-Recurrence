"""Extract locally from the user-accessed MSigDB 2025.1.Hs Entrez collection."""
from pathlib import Path
import sys
if len(sys.argv)!=3:
    raise SystemExit("Usage: python prepare_hallmark.py h.all.v2025.1.Hs.entrez.gmt OUTPUT.gmt")
programs={"HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT","HALLMARK_ESTROGEN_RESPONSE_EARLY",
          "HALLMARK_ESTROGEN_RESPONSE_LATE"}
found=[line for line in Path(sys.argv[1]).read_text(encoding="utf-8-sig").splitlines()
       if line.split("\t",1)[0] in programs]
assert len(found)==4 and all(len(line.split("\t"))==202 for line in found)
with Path(sys.argv[2]).open("x",encoding="utf8",newline="\n") as f:
    f.write("\n".join(found)+"\n")

