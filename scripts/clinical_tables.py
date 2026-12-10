"""Rebuild the main submission tables from their aggregate and patient-level inputs."""
import csv
import statistics as st
from collections import Counter
from pathlib import Path

M=Path("../pilot_plus")
S=Path("../gate_d")
prep=Path("tables")
def rd(p):
    with Path(p).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
def output(p,rows):
    with Path(p).open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t")
        w.writeheader()
        w.writerows(rows)

m=[q for q in rd(M/"data/processed/METABRIC_PATIENT_INPUT.tsv") if q["complete_main"]=="TRUE"]
s=rd(S/"data/processed/SCANB_PATIENT_INPUT.tsv")
sm=[q for q in rd(M/"data/processed/METABRIC_START_STOP.tsv") if q["complete_main"]=="TRUE"]
ss=rd(S/"data/processed/SCANB_START_STOP.tsv")
cross=rd(S/"HARMONIZED_CROSS_COHORT_RESULTS.tsv")
cifM=rd(M/"COMPETING_RISK_RESULTS.tsv")
cifS=rd(S/"SCANB_COMPETING_RISK_RESULTS.tsv")
risk_rd=rd(prep/"CIF_ABSOLUTE_RISK_DIFFERENCES.tsv")
N=lambda n:f"{n:,}"
def pct(n,d):return f"{N(n)} ({100*n/d:.1f}%)"
def summary(v):
    v=[float(x) for x in v if x]
    a=st.quantiles(v,method="inclusive")
    return f"{st.median(v):.1f} ({a[0]:.1f}–{a[2]:.1f})"
b=[]
for cohort,data in (("METABRIC",m),("SCAN-B",s)):
    n=len(data)
    count=Counter(r["grade"] for r in data)
    assert sum(count.values())==n
    grade=[count[str(i)] for i in (1,2,3)]
    value={
    "Primary model patients":N(n),
    "Diagnosis/reference year, range":f"{min(r.get('diagnosis_month',r.get('ref_year',''))[:4] for r in data)}–{max(r.get('diagnosis_month',r.get('ref_year',''))[:4] for r in data)}",
    "Age, years, median (IQR)":summary(r["age"] for r in data) if cohort=="METABRIC" else "—",
    "Age band upper label, median (IQR)":summary(r["ageBand"] for r in data) if cohort=="SCAN-B" else "—",
    "Tumor diameter, mm, median (IQR)":summary(r["size_mm"] for r in data),
    "Node-positive":pct(sum((float(r["nodes"])>0 if cohort=="METABRIC" else r["lnPos"]=="1") for r in data),n),
    "Histological grade 1":pct(grade[0],n),"Histological grade 2":pct(grade[1],n),"Histological grade 3":pct(grade[2],n),
    "Stage I":pct(sum(r["stage"]=="1" for r in data),n) if cohort=="METABRIC" else "—",
    "Stage II":pct(sum(r["stage"]=="2" for r in data),n) if cohort=="METABRIC" else "—",
    "Stage III":pct(sum(r["stage"]=="3" for r in data),n) if cohort=="METABRIC" else "—",
    "Tamoxifen recorded":pct(n,n) if cohort=="METABRIC" else "—",
    "Chemotherapy regimen documented":pct(sum(r["chemoDoc"]=="1" for r in data),n) if cohort=="METABRIC" else "—",
    "Chemotherapy NO/NA":pct(sum(r["chemoDoc"]=="0" for r in data),n) if cohort=="METABRIC" else "—",
    "Endo":pct(sum(r["treatment"]=="Endo" for r in data),n) if cohort=="SCAN-B" else "—",
    "ChemoEndo":pct(sum(r["treatment"]=="ChemoEndo" for r in data),n) if cohort=="SCAN-B" else "—",
    "Distant recurrences, 0–5 years":str(sum(int(q["event"]) for q in (sm if cohort=="METABRIC" else ss) if q["late"]=="0")),
    "Distant recurrences, 5–10 years":str(sum(int(q["event"]) for q in (sm if cohort=="METABRIC" else ss) if q["late"]=="1")),
    "At risk beyond year 5, primary analysis":str(sum(float(r["follow"])>1826.25 for r in data)),
    "At risk beyond year 10, before administrative truncation":str(sum(float(r["follow"])>3652.5 for r in data))}
    b.append(value)
t1=[{"Characteristic":k,"METABRIC":b[0][k],"SCAN-B":b[1][k]} for k in b[0]]
def est(r):return f'{float(r["HR"]):.3f} ({float(r["CI_low"]):.3f}–{float(r["CI_high"]):.3f})'
t2=[]
for cohort in ["METABRIC","SCAN-B"]:
    for name in [True,False]:
        sub={r["Contrast"]:r for r in cross if r["Cohort"]==cohort and r["Model"].startswith("Treatment-adjusted")==name}
        a=sub["Late/Early HR ratio"]
        t2.append({"Cohort":cohort,"Model":"Primary" if name else "Bridge","N":int(a["N"]),
                   "0–5 years HR (95% CI)":est(sub["Early HR"]),"5–10 years HR (95% CI)":est(sub["Late HR"]),
                   "Late/early HR ratio (95% CI)":est(a),"Interaction P":f'{float(a["P_two_sided"]):.6g}'})
def cif(r):return f'{100*float(r["CIF"]):.2f} ({100*float(r["CI_low"]):.2f}–{100*float(r["CI_high"]):.2f})'
t3=[]
for row in risk_rd:
    co=row["Cohort"]; sc=row["Scope"]; y=row["Years"]
    entry={r["Group"]:r for r in (cifM if co=="METABRIC" else cifS) if r["Scope"]==sc and r["Years"]==y}
    t3.append({"Cohort":co,"Horizon":"Years 5–10 conditional" if sc.startswith("Conditional") else f"Year {y} from diagnosis",
        "Grades 1–2, % (95% CI)":cif(entry["Grades 1-2"]),"Grade 3, % (95% CI)":cif(entry["Grade 3"]),
        "Difference, pp (95% CI)":f'{100*float(row["Risk_difference"]):.2f} ({100*float(row["CI_low"]):.2f}, {100*float(row["CI_high"]):.2f})'})
for table,obj in (("Table_1",t1),("Table_2",t3),("Table_3",t2)):
    output(prep/(table+".tsv"),obj)


