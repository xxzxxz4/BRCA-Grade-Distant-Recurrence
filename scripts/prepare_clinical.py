from pathlib import Path
from collections import Counter, defaultdict
import csv
import math
import sys
from statistics import median, quantiles

root=Path.cwd()
project=root.parent.parent
from openpyxl import load_workbook

P=Path("data/processed")
pp=Path("../pilot_plus")
source=pp/"data/raw/SCANB2022_S1.xlsx"
wb=load_workbook(source,read_only=True,data_only=True)
it=wb["SCANB.9206"].values
columns=next(it)
age=next(c for c in columns if c.startswith("Age ("))
all_rows=[dict(zip(columns,r)) for r in it]
wb.close()
five,ten=1826.25,3652.5

def emit(path, rows):
    assert rows
    with Path(path).open("w",encoding="utf8",newline="") as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter="\t")
        w.writeheader()
        w.writerows(rows)

def read(path):
    with Path(path).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
def finite(v): return isinstance(v,(float,int)) and math.isfinite(v)
def valid(t,e): return finite(t) and t>0 and e in (0,1)
def b(x): return str(x).upper()=="TRUE"

patient_counts=Counter(r["Patient"] for r in all_rows if b(r["Follow.up.cohort"]))
filters=[
 ("Author follow-up cohort",lambda r:b(r["Follow.up.cohort"])),
 ("Nonblank unique follow-up Patient",lambda r:bool(r["Patient"]) and patient_counts[r["Patient"]]==1),
 ("Invasive tumor, diagnostic reference",lambda r:r["OpBiopsy.InvCa"]=="Invasive cancer" and r["ReferenceSource"]=="IncaDiagnosisDate"),
 ("ER positive",lambda r:r["ER"]=="Positive"),
 ("Endo or ChemoEndo",lambda r:r["TreatGroup"] in ("Endo","ChemoEndo")),
 ("Grade 1 to 3",lambda r:r["NHG"] in (1,2,3)),
 ("Valid five-year age band",lambda r:r[age] in range(20,106,5)),
 ("Valid positive diameter (mm)",lambda r:finite(r["Size.mm"]) and r["Size.mm"]>0),
 ("Valid 0/1 node status",lambda r:r["LN"] in (0,1)),
 ("Valid author DRFi",lambda r:valid(r["DRFi_days"],r["DRFi_event"])),
]
old=[r for r in all_rows if all(f(r) for _,f in filters[:7])
     and finite(r["Size.mm"]) and r["LN"] in (0,1) and valid(r["DRFi_days"],r["DRFi_event"])]
assert len(old)==3316 and Counter(r["NHG"] for r in old)=={1:565,2:1926,3:825}
cohort=all_rows
flow=[dict(Step="Workbook assay rows",N=len(cohort),Excluded=0)]
excl=[dict(Source_row=i+2,Patient=r["Patient"],GEX_assay=r["GEX.assay"],First_exclusion="Included") for i,r in enumerate(cohort)]
for label,predicate in filters:
    fail={id(r) for r in cohort if not predicate(r)}
    for row,x in zip(all_rows,excl):
        if id(row) in fail:
            x["First_exclusion"]=label
    oldn=len(cohort)
    cohort=[r for r in cohort if id(r) not in fail]
    flow.append(dict(Step=label,N=len(cohort),Excluded=oldn-len(cohort)))
emit("SCANB_PATIENT_INCLUSION_FLOW.tsv",flow)
emit(P/"SCANB_ALL_INCLUSION.tsv",excl)

def aj_rule(t,e,u,d):
    if not valid(u,d):return None,None,"invalid OS"
    if e and d and u<t:return None,None,"DR after known death"
    end=min(t,u)
    if e and t<=u:
        return end,1,"DR same day as death" if t==u and d else "observed DR"
    if d and u<=t:return end,2,"death by DRFi censor"
    if d and u>t:return end,0,"death after DRFi censor"
    return end,0,"event outside common window" if e else ("OS censored before DRFi" if u<t else "joint or DRFi censor")

pat=[]
for r in cohort:
    t,e,u,d=(r[c] for c in ("DRFi_days","DRFi_event","OS_days","OS_event"))
    at,ae,rule=aj_rule(t,e,u,d)
    pat.append(dict(patient=r["Patient"],sample=r["Sample"],case=r["Case"],assay=r["GEX.assay"],ref_year=r["ReferenceYear"],
                    biopsy=r["BiopsyType"],pT=r["pT"],HER2=r["HER2"],grade=r["NHG"],g3=int(r["NHG"]==3),
                    ageBand=r[age],ageBand10=(r[age]-65)/10,size_mm=r["Size.mm"],size10=r["Size.mm"]/10,lnPos=r["LN"],
                    treatment=r["TreatGroup"],chemoEndo=int(r["TreatGroup"]=="ChemoEndo"),
                    follow=t,dr=e,os=u,death=d,aj_follow=at,aj_status=ae,aj_rule=rule))
emit(P/"SCANB_PATIENT_INPUT.tsv",pat)
holdout={"Source fields":Counter(r["aj_rule"] for r in pat)}
ep=[]
for group in ("Overall","Grades 1-2","Grade 3"):
    rows=[r for r in pat if group=="Overall" or (group=="Grade 3")==bool(r["g3"])]
    for key,n in sorted(Counter(r["aj_rule"] for r in rows).items()):
        ep.append(dict(Group=group,Endpoint="OS/DRFi order",Item=key,N=n))
    for field,val,e1,e2 in (("Author DRFi","follow","dr",1),("Common-censor","aj_follow","aj_status",1)):
        sub=[r for r in rows if r[val] is not None]
        for label,lo,hi in (("0-5",0,five),("5-10",five,ten)):
            summary={f"{label}: start at risk":sum(r[val]>lo for r in sub),
                     f"{label}: DR":sum(lo<r[val]<=hi and r[e1]==e2 for r in sub),
                     f"{label}: end at risk":sum(r[val]>hi for r in sub)}
            if field=="Common-censor": summary[f"{label}: competing death"]=sum(lo<r[val]<=hi and r[e1]==2 for r in sub)
            ep.extend(dict(Group=group,Endpoint=field,Item=k,N=v) for k,v in summary.items())
emit("SCANB_ENDPOINT_HARMONIZATION.tsv",ep)

base=[]
for group in ("Overall","Grades 1-2","Grade 3"):
    rr=[r for r in pat if group=="Overall" or (group=="Grade 3")==bool(r["g3"])]
    for col in ("grade","ageBand","lnPos","HER2","treatment","ref_year","biopsy","pT"):
        for val,n in sorted(Counter(str(r[col]) for r in rr).items()):
            base.append(dict(Group=group,Variable=col,Level=val,N=n,Median="",Q1="",Q3=""))
    a=[r["size_mm"] for r in rr]
    q=quantiles(a,n=4,method="inclusive")
    base.append(dict(Group=group,Variable="size_mm",Level="Continuous",N=len(a),Median=median(a),Q1=q[0],Q3=q[2]))
emit("SCANB_BASELINE_CHARACTERISTICS.tsv",base)

def intervals(data):
    out=[]
    for k,lo,hi in ((0,0,five),(1,five,ten)):
        for r in data:
            if r["follow"]>lo:
                out.append(dict(**r,start=lo,stop=min(r["follow"],hi),late=k,event=int(r["dr"] and r["follow"]<=hi),
                                lateG3=r["g3"]*k))
    return out
emit(P/"SCANB_START_STOP.tsv",intervals(pat))
meta=[]
for row in read(pp/"data/processed/METABRIC_PATIENT_INPUT.tsv"):
    if row["complete_main"]!="TRUE":continue
    band=math.ceil(math.floor(float(row["age"]))/5)*5
    if band not in range(20,106,5):continue
    meta.append(dict(patient=row["patient"],g3=int(row["g3"]),grade=int(row["grade"]),
                     ageBand=band,ageBand10=(band-65)/10,size10=float(row["size10"]),
                     lnPos=int(float(row["nodes"])>0),follow=float(row["follow"]),dr=int(row["status"]=="1")))
emit(P/"METABRIC_BRIDGE_PATIENT_INPUT.tsv",meta)
emit(P/"METABRIC_BRIDGE_START_STOP.tsv",intervals(meta))
print(f"Source {len(all_rows)} assay rows. Prior 3316 candidates, locked primary {len(pat)}. METABRIC bridge {len(meta)}.")
print(Counter(r["aj_rule"] for r in pat))

