import csv
import gzip
import math
import platform
import struct
from collections import Counter, defaultdict
from pathlib import Path

def read(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def equal(a, b, tolerance=2e-8):
    if abs(a-b) > tolerance:
        raise ValueError(f"{a} differs from {b} (tol={tolerance})")
    return abs(a-b)

def num(value):
    if value in ("", "NA"):
        return None
    return float(value)

year = 365.25
source = read("../../data/raw/Rueda_Supp_Table_5.txt")
patients = {}
flow = Counter()
for r in source:
    tdr, t, dr, death = map(num, (r["TDR"], r["T"], r["DR"], r["Death"]))
    checks = (
        r["ER.Status"] == "pos", r["HT"] == "TAM", r["Stage"] in ("1", "2", "3"),
        r["Grade"] in ("1", "2", "3"), r["Complete.Rec.History"] == "YES",
        tdr is not None and t is not None and tdr > 0 and t > 0
        and dr in (0,1) and death in (0,1) and (not dr or tdr <= t),
    )
    flow[0] += 1
    for i, passed in enumerate(checks, start=1):
        if not passed:
            break
        flow[i] += 1
    else:
        follow = tdr if dr else min(tdr, t)
        status = 1 if dr else 2 if death and t <= tdr else 0
        grade = int(r["Grade"])
        age, size, nodes = map(num, (r["Age.At.Diagnosis"],r["Size"],r["Lymph.Nodes.Positive"]))
        ctdoc = int(r["CT"] not in ("NO/NA", "", "NA", "N/A"))
        key = r["METABRIC.ID"]
        assert key not in patients
        patients[key] = (follow, status, grade, age, size, nodes, ctdoc)
        flow[7] += int(None not in (age, size, nodes))

prior_pool = read("data/processed/METABRIC_PATIENT_INPUT.tsv")
assert list(patients) == [row["patient"] for row in prior_pool]
assert [flow[i] for i in range(8)] == [int(r["N"]) for r in read("PATIENT_INCLUSION_FLOW.tsv")]
for row in prior_pool:
    expected = patients[row["patient"]]
    assert tuple(num(row[k]) for k in ("follow","status","grade","age","size_mm","nodes","chemoDoc")) == expected

def group_in(grade, label):
    return label=="Overall" or (grade==3)==(label=="Grade 3")

def intervals(pid, raw):
    t, status, grade, age, size, nodes, chemo = raw
    g = int(grade==3)
    for late in range(2):
        start, end = (5*late*year, (5+5*late)*year)
        if t>start:
            y = int(status==1 and t<=end)
            design = (g,g*late,age/10,None if size is None else size/10,nodes,chemo)
            yield (pid,start,min(end,t),y,design)

all_intervals = [x for pid,x in patients.items() for x in intervals(pid,x)]
indexed = {(pid,b):(e,y,x) for pid,b,e,y,x in all_intervals}
assert len(indexed)==1397
for r in read("data/processed/METABRIC_START_STOP.tsv"):
    key = (r["patient"], float(r["start"]))
    end, y, x = indexed.pop(key)
    assert end==float(r["stop"]) and y==int(r["event"])
    for a,b in zip(x,(num(r[k]) for k in ("g3","lateG3","age10","size10","nodes","chemoDoc"))):
        assert (a is None and b is None) or (a is not None and b is not None and abs(a-b)<1e-12)
assert not indexed
for r in read("METABRIC_RISK_SETS.tsv"):
    lower, upper = (v*year for v in map(int,r["Window"].split("-")))
    group = [x for x in patients.values() if group_in(x[2],r["Grade_group"])
             and (r["Sample"]=="all eligible" or None not in x[3:6])]
    assert sum(x[0]>lower for x in group)==int(r["At_risk_at_start"])
    assert sum(x[0]>upper for x in group)==int(r["At_risk_strictly_after_end"])
    assert sum(lower<x[0]<=upper and x[1]==1 for x in group)==int(r["DR"])
    assert sum(lower<x[0]<=upper and x[1]==2 for x in group)==int(r["Competing_death"])
    equal(sum(max(0,min(x[0],upper)-lower) for x in group)/year,float(r["Person_years"]))

def mat_inverse(a):
    n = len(a)
    work = [list(a[i])+[float(i==j) for j in range(n)] for i in range(n)]
    for i in range(n):
        pivot = max(range(i,n),key=lambda j:abs(work[j][i]))
        work[i],work[pivot] = work[pivot],work[i]
        scale = work[i][i]
        work[i] = [x/scale for x in work[i]]
        for j in range(n):
            if j!=i:
                coef=work[j][i]
                work[j]=[x-coef*y for x,y in zip(work[j],work[i])]
    return [r[n:] for r in work]

def independent_efron(rows,covdim):
    design = [x[-1][:covdim] for x in rows]
    events = defaultdict(list)
    for i, row in enumerate(rows):
        if row[3]:
            events[row[2]].append(i)
    risk = {t:[i for i,row in enumerate(rows) if row[1]<t<=row[2]] for t in events}
    second = [(a,b) for a in range(covdim) for b in range(a+1)]
    moments = [(1,*x,*(x[a]*x[b] for a,b in second)) for x in design]
    def compute(beta):
        eta = [sum(b*x for b,x in zip(beta,row)) for row in design]
        weights = list(map(math.exp,eta))
        stats = [tuple(w*x for x in m) for w,m in zip(weights,moments)]
        score = [0.0]*covdim
        info = [[0.0]*covdim for _ in beta]
        loglik = 0.0
        def totals(idx):
            return [sum(v) for v in zip(*(stats[i] for i in idx))]
        for t,e in events.items():
            loglik += sum(eta[i] for i in e)
            for j in range(covdim):
                score[j] += sum(design[i][j] for i in e)
            rstats, estats = totals(risk[t]), totals(e)
            for k in range(len(e)):
                frac = k/len(e)
                denom = rstats[0]-frac*estats[0]
                loglik -= math.log(denom)
                mean = [(rstats[1+j]-frac*estats[1+j])/denom for j in range(covdim)]
                for j,val in enumerate(mean):
                    score[j] -= val
                for idx,(a,b) in enumerate(second):
                    offset = 1+covdim+idx
                    inc = (rstats[offset]-frac*estats[offset])/denom-mean[a]*mean[b]
                    info[a][b] += inc
                    if a!=b:
                        info[b][a] += inc
        return loglik,score,info
    beta=[0.0]*covdim
    for _ in range(30):
        ll, score, info=compute(beta)
        variance=mat_inverse(info)
        change=[sum(a*b for a,b in zip(row,score)) for row in variance]
        if max(map(abs,change))<1e-11:
            return beta,variance,ll
        step=1.0
        while step>1e-8:
            proposal=[a+step*b for a,b in zip(beta,change)]
            if compute(proposal)[0] >= ll-2e-12:
                beta=proposal
                break
            step/=2
        else:
            raise ValueError("Line search failed")
    raise ValueError("Newton maximization did not converge")

out=[]
cox = read("PRIMARY_TIME_VARYING_COX_RESULTS.tsv")
normal975=1.959963984540054
for label,subset,dims in (
    ("Adjusted primary",[r for r in all_intervals if None not in r[-1]],6),
    ("Crude eligible",all_intervals,2),
):
    beta,var,ll=independent_efron(subset,dims)
    if dims==6:
        equal(ll,float(next(r for r in read("MODEL_DIAGNOSTICS.tsv") if r["Check"]=="Log partial likelihood")["Statistic"]))
        for i,row in enumerate(read("data/processed/COX_COEFFICIENTS.tsv")):
            equal(float(row["Beta"]),beta[i])
            equal(float(row["SE"]),math.sqrt(var[i][i]))
    for c,a,b in (("Early HR",1,0),("Late HR",1,1),("Late/Early HR ratio",0,1)):
        est=a*beta[0]+b*beta[1]
        se=math.sqrt(a*a*var[0][0]+2*a*b*var[0][1]+b*b*var[1][1])
        values=(math.exp(est),math.exp(est-normal975*se),math.exp(est+normal975*se),
                math.erfc(abs(est/se)/math.sqrt(2)))
        r=next(r for r in cox if r["Model"]==label and r["Contrast"]==c)
        for k,v in zip(("HR","CI_low","CI_high","P_two_sided"),values):
            out.append((label,c,k,v,float(r[k]),equal(v,float(r[k]))))

def aj(history,horizons):
    remaining=sum(sum(counts) for counts in history.values())
    s=1.0
    cif=0.0
    answer=[]
    end=iter(horizons)
    h=next(end,None)
    for t in sorted(history):
        while h is not None and t>h:
            answer.append(cif)
            h=next(end,None)
        if h is None:
            break
        cens,dr,death=history[t]
        cif += s*dr/remaining
        s *= 1-(dr+death)/remaining
        remaining -= cens+dr+death
    while h is not None:
        answer.append(cif)
        h=next(end,None)
    return answer

def history(rows):
    h=defaultdict(lambda:[0,0,0])
    for t,status,*_ in rows:
        if t>10*year:
            t,status=10*year,0
        h[t][status]+=1
    return h

def quantile(values,q):
    values=sorted(values)
    pos=q*(len(values)-1)
    j=math.floor(pos)
    return values[j]+(pos-j)*(values[j+1]-values[j])

aj_rows=read("COMPETING_RISK_RESULTS.tsv")
boot=0
with gzip.open("data/processed/AJ_BOOTSTRAP_DRAWS.u16.gz","rb") as f:
    for meta in read("data/processed/AJ_BOOTSTRAP_MANIFEST.tsv"):
        scope,label=meta["Scope"],meta["Group"]
        conditional=scope=="Conditional at 5 years"
        group=[r for r in patients.values() if group_in(r[2],label) and (not conditional or r[0]>5*year)]
        horizons=[10*year] if conditional else [5*year,10*year]
        n=int(meta["N"])
        assert len(group)==n
        full=aj(history(group),horizons)
        samples=[]
        for _ in range(int(meta["B"])):
            ids=struct.unpack(f"<{n}H",f.read(2*n))
            assert min(ids)>0 and max(ids)<=n
            samples.append(aj(history(group[i-1] for i in ids),horizons))
            boot+=1
        for i,(h,point) in enumerate(zip(horizons,full)):
            r=next(r for r in aj_rows if r["Scope"]==scope and r["Group"]==label and float(r["Years"])==h/year)
            assert n==int(r["N_start"])
            assert sum(g[0]>h for g in group)==int(r["N_risk_strictly_after"])
            assert sum(g[0]<=h and g[1]==1 for g in group)==int(r["DR"])
            assert sum(g[0]<=h and g[1]==2 for g in group)==int(r["Competing_death"])
            b=list(s[i] for s in samples)
            for k,v in zip(("CIF","CI_low","CI_high"),(point,quantile(b,.025),quantile(b,.975))):
                out.append((scope,label+f", year {h/year:g}",k,v,float(r[k]),equal(v,float(r[k]))))
    assert not f.read(1)
with Path("logs/INDEPENDENT_NUMERIC_COMPARISON.tsv").open("w",encoding="utf-8",newline="") as f:
    w=csv.writer(f,delimiter="\t")
    w.writerow(("Result","Contrast","Metric","Independent","Primary_implementation","Absolute_error"))
    w.writerows(out)
print(f"Python {platform.python_version()}, independent population {len(patients)}, intervals {len(all_intervals)}, bootstrap draws {boot}")
print(f"Compared {len(out)} Cox and AJ quantities; max absolute difference {max(row[-1] for row in out):.5g}.")

