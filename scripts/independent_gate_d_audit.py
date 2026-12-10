import csv
import gzip
import math
import statistics
import struct
import sys
from collections import Counter, defaultdict
from pathlib import Path

from efron_reference import independent_efron, aj, history, quantile
from openpyxl import load_workbook
old=Path("../pilot_plus")

def read(path):
    opening=gzip.open if str(path).endswith(".gz") else open
    with opening(path,"rt",encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

log=[]
def check(label,expected,observed,tol=5e-8):
    err=abs(expected-observed)
    assert err<=tol,(label,expected,observed,err)
    log.append((label,expected,observed,err))

year=365.25
book=load_workbook(old/"data/raw/SCANB2022_S1.xlsx",read_only=True,data_only=True)
values=iter(book["SCANB.9206"].values)
keys=next(values)
i={v:n for n,v in enumerate(keys)}
age=i[next(v for v in keys if v.startswith("Age ("))]
records=[r for r in values if r[i["Follow.up.cohort"]]=="TRUE"]
book.close()
unique=Counter(r[i["Patient"]] for r in records)
people={}
cohortflow=[9206,len(records)]
def f(name):return i[name]

for row in records:
    p=row[f("Patient")]
    dr,d,td,os=(row[f(n)] for n in ("DRFi_event","OS_event","DRFi_days","OS_days"))
    grade,ageband,diam,ln=(row[f(n)] for n in ("NHG",keys[age],"Size.mm","LN"))
    checks=(p and unique[p]==1, row[f("ReferenceSource")]=="IncaDiagnosisDate" and row[f("OpBiopsy.InvCa")]=="Invasive cancer",
            row[f("ER")]=="Positive",row[f("TreatGroup")] in ("Endo","ChemoEndo"),
            grade in (1,2,3),ageband in range(20,106,5),
            isinstance(diam,(int,float)) and 0<diam<math.inf,ln in (0,1),
            isinstance(td,(int,float)) and td>0 and dr in (0,1))
    if len(cohortflow)==2:
        cohortflow.extend([0]*len(checks))
    for j,k in enumerate(checks,2):
        if not k:break
        cohortflow[j]+=1
    else:
        g=int(grade==3)
        c=int(row[f("TreatGroup")]=="ChemoEndo")
        if d not in (0,1) or not isinstance(os,(int,float)) or os<=0 or (dr and d and os<td):
            joint=(None,None)
        else:
            joint=(min(td,os),1 if dr and td<=os else 2 if d and os<=td else 0)
        people[p]=(td,dr,g,(ageband-65)/10,diam/10,ln,c,*joint)
assert cohortflow==[int(r["N"]) for r in read("SCANB_PATIENT_INCLUSION_FLOW.tsv")]
source=read("data/processed/SCANB_PATIENT_INPUT.tsv")
assert list(people)==[r["patient"] for r in source]
srows=[]
for r in source:
    pid=r["patient"]
    t,dr,g,a,size,ln,chemo,at,ast=people[pid]
    item=["follow","dr","g3","ageBand10","size10","lnPos","chemoEndo","aj_follow","aj_status"]
    assert tuple(float(r[k]) if r[k] else None for k in item)==people[pid]
    for k in (0,1):
        if t>5*k*year:
            srows.append((pid,5*k*year,min((5*k+5)*year,t),int(t<=(5*k+5)*year and dr),
                          (g,g*k,a,size,ln,chemo)))
ss=read("data/processed/SCANB_START_STOP.tsv")
rebuild={(p,lo):(hi,e,x) for p,lo,hi,e,x in srows}
for r in ss:
    hi,e,x=rebuild.pop((r["patient"],float(r["start"])))
    assert (hi,e,x)==(float(r["stop"]),int(r["event"]),tuple(float(r[k]) for k in
          ("g3","lateG3","ageBand10","size10","lnPos","chemoEndo")))
assert not rebuild
assert [sum(x[3] for x in srows if x[1]==v) for v in (0,5*year)]==[152,54]

contrasts=((1,0,"Early HR"),(1,1,"Late HR"),(0,1,"Late/Early HR ratio"))
def assess(rows,n,name,expected,variables=(0,1),contrast_def=contrasts):
    beta,v,ll=independent_efron(rows,n)
    a,b=variables
    for i,j,c in contrast_def:
        est=i*beta[a]+j*beta[b]
        se=math.sqrt(i*i*v[a][a]+j*j*v[b][b]+2*i*j*v[a][b])
        rr=expected[c]
        measurements=dict(HR=math.exp(est),CI_low=math.exp(est-1.959963984540054*se),
              CI_high=math.exp(est+1.959963984540054*se),P_two_sided=math.erfc(abs(est/se)/math.sqrt(2)))
        for key,obs in measurements.items():
            if rr.get(key):check(f"{name} {c} {key}",float(rr[key]),obs)
    return beta,v,ll

scan_expected={r["Contrast"]:r for r in read("SCANB_TIME_VARYING_COX_RESULTS.tsv")}
beta,v,ll=assess(srows,6,"SCAN-B primary",scan_expected)
for j,r in enumerate(read("data/processed/SCANB_COX_COEFFICIENTS.tsv")):
    check(f"SCAN-B coefficient {r['Term']}",float(r["Beta"]),beta[j])
    check(f"SCAN-B SE {r['Term']}",float(r["SE"]),math.sqrt(v[j][j]))
for a,r in enumerate(read("data/processed/SCANB_COX_COVARIANCE.tsv")):
    for b,k in enumerate(("g3","lateG3","ageBand10","size10","lnPos","chemoEndo")):
        check(f"SCAN-B covariance {a},{b}",float(r[k]),v[a][b])
check("SCAN-B log partial likelihood",float(next(r["Statistic"] for r in read("SCANB_MODEL_DIAGNOSTICS.tsv")
                                                if r["Term"]=="Full")),ll)
cross=read("HARMONIZED_CROSS_COHORT_RESULTS.tsv")
for cohort in ("SCAN-B","METABRIC"):
    if cohort=="SCAN-B": rows=srows
    else:
        rows=[]
        for r in read(old/"data/processed/METABRIC_PATIENT_INPUT.tsv"):
            if r["complete_main"]!="TRUE":continue
            band=math.ceil(math.floor(float(r["age"]))/5)*5
            if band not in range(20,106,5):continue
            t=float(r["follow"])
            g=int(r["grade"]=="3")
            for k in (0,1):
                lo,hi=5*k*year,5*(k+1)*year
                if t>lo:
                    rows.append((r["patient"],lo,min(t,hi),int(r["status"]=="1" and t<=hi),
                                 (g,g*k,(band-65)/10,float(r["size_mm"])/10,int(float(r["nodes"])>0))))
        exported=read("data/processed/METABRIC_BRIDGE_START_STOP.tsv")
        keyed={(pid,start):(stop,event,design) for pid,start,stop,event,design in rows}
        for r in exported:
            stop,event,design=keyed.pop((r["patient"],float(r["start"])))
            assert stop==float(r["stop"]) and event==int(r["event"])
            assert all(abs(a-float(r[k]))<1e-12 for a,k in zip(design,("g3","lateG3","ageBand10","size10","lnPos")))
        assert not keyed
    assess(rows,5,cohort+" bridge",{r["Contrast"]:r for r in cross
                                  if r["Cohort"]==cohort and r["Model"]=="Common-covariate bridge"})
with gzip.open("data/processed/AJ_BOOTSTRAP_DRAWS.u16.gz","rb") as f:
    aj_table=read("SCANB_COMPETING_RISK_RESULTS.tsv")
    for r in read("data/processed/AJ_BOOTSTRAP_MANIFEST.tsv"):
        scope,g=r["Scope"],r["Group"]
        eligible=[(y[7],y[8]) for y in people.values() if y[7] is not None and
             (g=="Overall" or bool(y[2])==(g=="Grade 3")) and (scope=="From diagnosis" or y[7]>5*year)]
        times=[5*year,10*year] if scope=="From diagnosis" else [10*year]
        n=len(eligible)
        assert n==int(r["N"])
        values=aj(history(eligible),times)
        draws=[]
        for _ in range(int(r["B"])):
            ids=struct.unpack(f"<{n}H",f.read(2*n))
            draws.append(aj(history(eligible[i-1] for i in ids),times))
        for j,t in enumerate(times):
            ref=next(q for q in aj_table if q["Scope"]==scope and q["Group"]==g and float(q["Years"])==t/year)
            assert int(ref["N_risk_strictly_after"])==sum(time>t for time,event in eligible)
            assert int(ref["DR"])==sum(time<=t and event==1 for time,event in eligible)
            assert int(ref["Competing_death"])==sum(time<=t and event==2 for time,event in eligible)
            for k,vv in zip(("CIF","CI_low","CI_high"),(values[j],quantile([a[j] for a in draws],.025),quantile([a[j] for a in draws],.975))):
                check(f"AJ {scope} {g} {t} {k}",float(ref[k]),vv)
    assert not f.read(1)
with Path("logs/INDEPENDENT_CLINICAL_NUMERICAL_QC.tsv").open("w",encoding="utf8",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(("Quantity","Original","Independent","Absolute_difference"))
    w.writerows(log)
print(f"Independently reconstructed {len(people)} patients and {len(srows)} intervals, compared {len(log)} clinical values, max error {max(a[3] for a in log):.4g}")

