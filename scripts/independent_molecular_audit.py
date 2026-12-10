import csv
import gzip
import math
import statistics as st
from collections import defaultdict
from pathlib import Path
from efron_reference import independent_efron, quantile

def read(path):
    op=gzip.open if str(path).endswith(".gz") else open
    with op(path,"rt",encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
old=Path("../pilot_plus")
x=read("data/raw/METABRIC_SELECTED_ENTREZ_LOG2.tsv.gz")
p={r["patient"]:r for r in read(old/"data/processed/METABRIC_PATIENT_INPUT.tsv") if r["complete_main"]=="TRUE"}
ids={r["patient"] for r in x}&p.keys()
x={r["patient"]:r for r in x if r["patient"] in ids}
params=read("data/processed/METABRIC_PROGRAM_GENE_PARAMETERS.tsv")
table=read("MOLECULAR_DISCOVERY_RESULTS.tsv")
primary=["HALLMARK_E2F_TARGETS","HALLMARK_G2M_CHECKPOINT","HALLMARK_ESTROGEN_RESPONSE_EARLY","HALLMARK_ESTROGEN_RESPONSE_LATE"]
out=[]
def comp(key,a,b,tol=5e-8):
    assert abs(a-b)<tol,(key,a,b)
    out.append((key,a,b,abs(a-b)))
options={r["Program"]:r for r in read("MOLECULAR_DATA_QC.tsv")}
separate_inputs=defaultdict(dict)
for r in read("data/processed/MOLECULAR_START_STOP.tsv"):
    separate_inputs[r["Program"]][(r["patient"],float(r["start"]))]=r
model_p={}
limits=("Wald_CI_low","Wald_CI_high")
for program in primary:
    pp=[row for row in params if row["Program"]==program]
    all_ids=next(line.strip().split("\t")[2:] for line in (old/"data/raw/MSIGDB_HALLMARK_2025_1_ENTREZ_SELECTED.gmt").read_text().splitlines() if line.split("\t")[0]==program)
    assert {r["Entrez"] for r in pp}==set(all_ids)
    z=defaultdict(list)
    used=0
    for r in pp:
        gene="g"+r["Entrez"]
        vals={k:float(v[gene]) for k,v in x.items() if v[gene]}
        use=len(vals)>=.95*len(x) and len(vals)>1 and st.stdev(vals.values())>0
        assert use==(r["Used"]=="TRUE")
        assert len(vals)==int(r["Finite_N"])
        if use:
            used+=1
            m,sd=st.mean(vals.values()),st.stdev(vals.values())
            comp(program+" "+gene+" mean",float(r["Mean"]),m)
            comp(program+" "+gene+" sd",float(r["SD"]),sd)
            for k,v in vals.items():z[k].append((v-m)/sd)
    assert used==int(options[program]["Used_genes"])
    z={k:st.mean(v) for k,v in z.items() if len(v)>=.8*used}
    m,sd=st.mean(z.values()),st.stdev(z.values())
    z={k:(a-m)/sd for k,a in z.items()}
    scores=[r for r in read("data/processed/METABRIC_PATIENT_PROGRAM_SCORES.tsv") if r["Program"]==program and r["Used"]=="TRUE"]
    assert len(scores)==len(z)==int(options[program]["Analytic_N"])
    for r in scores:comp(program+" "+r["patient"]+" score",float(r["Score_z"]),z[r["patient"]])
    rows=[]
    checkrows=separate_inputs[program]
    for pid,score in z.items():
        raw=p[pid]
        time=float(raw["follow"])
        g=int(raw["grade"]=="3")
        for late in (0,1):
            lo=late*1826.25
            hi=lo+1826.25
            if time<=lo:continue
            stop=min(time,hi)
            event=int(raw["status"]=="1" and time<=hi)
            d=(g,g*late,float(raw["age"])/10,float(raw["size_mm"])/10,float(raw["nodes"]),int(raw["chemoDoc"]),
               score,late*score)
            src=checkrows.pop((pid,lo))
            assert stop==float(src["stop"]) and event==int(src["event"])
            assert all(abs(a-float(src[k]))<1e-12 for a,k in
                zip(d,("g3","lateG3","age10","size10","nodes","chemoDoc","score_z","lateScore")))
            rows.append((pid,lo,stop,event,d))
    assert not checkrows
    a,va,lla=independent_efron(rows,6)
    b,vb,llb=independent_efron(rows,8)
    rr={r["Estimand"]:r for r in table if r["Program"]==program}
    tests={
      "Program early HR":(b[6],vb[6][6]),"Program late HR":(b[6]+b[7],vb[6][6]+vb[7][7]+2*vb[6][7]),
      "Program late/early HR ratio":(b[7],vb[7][7]),"Grade late/early ratio, clinical model":(a[1],va[1][1]),
      "Grade late/early ratio, extended model":(b[1],vb[1][1]),
      "Change in grade interaction, log scale":(b[1]-a[1],None)}
    for k,(est,var) in tests.items():
        r=rr[k]
        comp(program+" "+k+" log estimate",float(r["Log_estimate"]),est)
        if var:
            se=math.sqrt(var)
            comp(program+" "+k+" SE",float(r["SE"]),se)
            for fld,sgn in zip(limits,(-1,1)):
                comp(program+" "+k+" "+fld,float(r[fld]),math.exp(est+sgn*1.959963984540054*se))
            if r["P"]:
                v=math.erfc(abs(est/se)/math.sqrt(2))
                comp(program+" "+k+" p",float(r["P"]),v)
                if k=="Program late/early HR ratio":model_p[program]=v
    draws=[r for r in read("data/processed/MOLECULAR_BOOTSTRAP_DRAWS.tsv.gz") if r["Program"]==program]
    draw_values=[[float(d[k]) for k in ("Base_grade","Ext_grade","Delta_grade","Score_early","Score_interaction")] for d in draws]
    assert len(draw_values)==2000
    for k,selector in {
       "Program early HR":lambda z:z[3],"Program late HR":lambda z:z[3]+z[4],"Program late/early HR ratio":lambda z:z[4],
       "Grade late/early ratio, clinical model":lambda z:z[0],"Grade late/early ratio, extended model":lambda z:z[1],
       "Change in grade interaction, log scale":lambda z:z[2]}.items():
        values=[selector(d) for d in draw_values]
        for q,field in ((.025,"Bootstrap_log_low"),(.975,"Bootstrap_log_high")):
            comp(program+" "+k+" "+field,float(rr[k][field]),quantile(values,q))
ranked=sorted((model_p[k],k) for k in primary[1:])
previous=1
for i in range(3,0,-1):
    p,k=ranked[i-1]
    adjusted=min(previous,p*3/i)
    previous=adjusted
    reported=next(r["BH_secondary_interaction"] for r in table if r["Program"]==k and r["Estimand"]=="Program late/early HR ratio")
    comp(k+" BH",float(reported),adjusted)
with Path("logs/INDEPENDENT_MOLECULAR_NUMERICAL_QC.tsv").open("w",encoding="utf8",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(("Quantity","Original","Independent","Absolute_difference"))
    w.writerows(out)
print(f"Recomputed molecular scores, nested Cox fits, bootstrap interval endpoints and BH: {len(out)} numerical comparisons, max error {max(r[-1] for r in out):.5g}")

