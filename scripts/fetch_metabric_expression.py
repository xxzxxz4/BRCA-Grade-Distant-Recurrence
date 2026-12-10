import csv
import gzip
import hashlib
import json
import math
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request,urlopen
from urllib.error import HTTPError
import time

old=Path("../pilot_plus")
clinical=old/"data/processed/MOLECULAR_COVERAGE_PATIENTS.tsv"
gmt=old/"data/raw/MSIGDB_HALLMARK_2025_1_ENTREZ_SELECTED.gmt"
url="https://www.cbioportal.org/api/molecular-profiles/brca_metabric_mrna/molecular-data/fetch?projection=SUMMARY"
with clinical.open(encoding="utf8",newline="") as f:
    ids=sorted(r["Patient"] for r in csv.DictReader(f,delimiter="\t") if r["Primary_mRNA_match"]=="1")
assert len(ids)==len(set(ids))==561
sets={row[0]:set(map(int,row[2:])) for row in (line.split("\t") for line in gmt.read_text(encoding="utf8").splitlines())}
genes=sorted(set.union(*sets.values()))
def fetch(item):
    i,gs=item
    data=json.dumps({"sampleIds":ids,"entrezGeneIds":gs}).encode()
    req=Request(url,data=data,headers={"Content-Type":"application/json","Accept":"application/json",
                      "Accept-Encoding":"gzip","User-Agent":"BRCA research Gate D public expression/1"})
    for attempt in range(3):
        try:
            with urlopen(req,timeout=40) as f:
                raw=f.read(8_000_001)
                if len(raw)>8_000_000:
                    raise ValueError("bounded expression batch exceeds 8 MB")
                payload=gzip.decompress(raw) if f.headers.get("Content-Encoding")=="gzip" else raw
            break
        except HTTPError as ex:
            if ex.code not in (429,502,503,504) or attempt==2:
                raise
            delay=ex.headers.get("Retry-After", "20")
            seconds=max(5,min(60,int(delay))) if delay.isdecimal() else 20
            print("bounded retry",i,ex.code,seconds,flush=True)
            time.sleep(seconds)
    records=json.loads(payload)
    assert all(r["sampleId"] in ids and r["entrezGeneId"] in gs for r in records)
    return i,records,(i,len(gs),len(ids),len(records),len(raw),hashlib.sha256(payload).hexdigest(),
                      hashlib.sha256(data).hexdigest())
items=list(enumerate(genes[i:i+40] for i in range(0,len(genes),40)))
combined={}
audit=[]
missing=Counter()
conflicts=set()
duplicate=0
with ThreadPoolExecutor(max_workers=2) as pool:
    for i,rs,log in pool.map(fetch,items):
        audit.append(log)
        for row in rs:
            key=(row["sampleId"],row["entrezGeneId"])
            v=row.get("value")
            if v is None or not math.isfinite(float(v)):
                missing["non_finite"]+=1
                continue
            v=float(v)
            if key in combined:
                if combined[key]==v: duplicate+=1
                else: conflicts.add(key)
            combined[key]=v
        print("completed expression batch",i+1,len(rs),flush=True)
for key in conflicts:combined.pop(key,None)
with gzip.open("data/raw/METABRIC_SELECTED_ENTREZ_LOG2.tsv.gz","wt",encoding="utf8",newline="") as out:
    w=csv.writer(out,delimiter="\t")
    w.writerow(("patient",*(f"g{g}" for g in genes)))
    for pid in ids:
        w.writerow((pid,*(combined.get((pid,g),"") for g in genes)))
with Path("logs/METABRIC_EXPRESSION_FETCH.tsv").open("w",encoding="utf8",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(("batch","requested_genes","requested_patients","response_rows","transfer_bytes","decoded_response_SHA256","request_SHA256","route"))
    w.writerows((*x,url) for x in audit)
with Path("logs/METABRIC_EXPRESSION_FETCH_SUMMARY.json").open("w",encoding="utf8") as f:
    json.dump(dict(n_patients=len(ids),n_entrez=len(genes),finite_unique=len(combined),
                duplicate_identical=duplicate,conflicts_set_missing=len(conflicts),invalid_values=dict(missing)),f,indent=2)

