"""Independent Newton optimization of the exact planned Efron approximation."""
import csv
import math
from pathlib import Path
import sys

import numpy as np

root = Path(sys.argv[1])
r = root/"reports"

def read(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

terms = ["g3","lateG3","age10","size10","nodes","chemoDoc"]
programs = ["Grade","E2F","G2M","Estrogen_early","Estrogen_late"]
coef = read(r/"Model_Coefficients.tsv")
cov = read(r/"Model_Covariance_Matrices.tsv")
versions = {
    2026: read(r/"SCANB_2026_Program_Results.tsv"),
    2022: read(r/"SCANB_2022_Sensitivity_Results.tsv"),
}

def risk_sets(x, start, stop, event):
    # On these real integer-day endpoints no event is within aeqSurv tolerance
    # of a different observed time. Interior boundaries stay 1826.25 and 3652.5.
    times = np.unique(stop[event])
    sets = []
    for t in times:
        ir = np.flatnonzero((start < t) & (stop >= t))
        ie = np.flatnonzero((stop == t) & event)
        sets.append((ir,ie,x[ir],x[ie],x[ie].sum(axis=0)))
    return sets

def likelihood(x, rs, b):
    eta=x@b
    shift=eta.max()
    wt=np.exp(eta-shift)
    ll=0.0
    score=np.zeros_like(b)
    info=np.zeros((b.size,b.size))
    for ir,ie,xr,xe,sum_event_x in rs:
        r0=wt[ir].sum()
        d0=wt[ie].sum()
        rr=xr*wt[ir,None]; dd=xe*wt[ie,None]
        r1=rr.sum(axis=0); d1=dd.sum(axis=0)
        r2=rr.T@xr; d2=dd.T@xe
        k=ie.size
        frac=np.arange(k)/k
        denom=r0-frac*d0
        mean=(r1-frac[:,None]*d1)/denom[:,None]
        ll+=eta[ie].sum()-np.log(denom).sum()-shift*k
        score+=sum_event_x-mean.sum(axis=0)
        info+=r2*np.sum(1/denom)-d2*np.sum(frac/denom)-mean.T@mean
    return float(ll),score,info

def fit(x,start,stop,event):
    rs=risk_sets(x,start,stop,event)
    b=np.zeros(x.shape[1])
    for _ in range(20):
        ll,u,i=likelihood(x,rs,b)
        step=np.linalg.solve(i,u)
        if np.max(np.abs(step)) < 2e-11:
            break
        b+=step
    else:
        raise RuntimeError("Independent Newton failed to converge")
    return ll,b,np.linalg.inv(i)

output=[]
for ver, scan_rows in versions.items():
    raw=read(root/f"private/SCANB_{ver}_Start_Stop_Private.tsv")
    start,stop,event_array=(np.array([float(r[k]) for r in raw]) for k in ("start","stop","event"))
    event=event_array.astype(bool)
    ts=np.unique(np.r_[start,stop])
    assert np.all(np.diff(ts)>1e-6)
    matrix=np.array([[float(r[k]) for k in terms] for r in raw])
    late=np.array([float(r["late"]) for r in raw])
    for program in programs:
        x=matrix
        names=terms
        if program!="Grade":
            z=np.array([float(r[program]) for r in raw])
            x=np.column_stack((matrix,z,z*late))
            names=terms+["score","lateScore"]
        ll,b,v=fit(x,start,stop,event)
        rr={d["Term"]:d for d in coef if d["Version"]==str(ver) and d["Program"]==program and d["Variance"]=="model"}
        vv={(d["Row_term"],d["Column_term"]):float(d["Covariance"]) for d in cov
            if d["Version"]==str(ver) and d["Program"]==program and d["Variance"]=="model"}
        b_err=max(abs(b[j]-float(rr[k]["Coefficient"])) for j,k in enumerate(names))
        v_err=max(abs(v[i,j]-vv[k,t]) for i,k in enumerate(names) for j,t in enumerate(names))
        ll_err=abs(ll-float(rr[names[0]]["Loglik"]))
        score_err=""
        if program!="Grade":
            ll0,b0,_=fit(x[:,:-1],start,stop,event)
            _,u0,i0=likelihood(x,risk_sets(x,start,stop,event),np.r_[b0,0.0])
            information=i0[-1,-1]-i0[-1,:-1]@np.linalg.solve(i0[:-1,:-1],i0[:-1,-1])
            chi=u0[-1]**2/information
            row=next(t for t in scan_rows if t["Program"]==program and t["Variance"]=="model" and t["Contrast"]=="Late/early interaction")
            score_err=abs(math.erfc(math.sqrt(chi/2))-float(row["Score_P"]))
            lrt_err=abs(math.erfc(math.sqrt(ll-ll0))-float(row["LRT_P"]))
            assert max(score_err,lrt_err)<2e-8, (ver,program,score_err,lrt_err)
        assert max(b_err,v_err,ll_err)<2e-8, (ver,program,b_err,v_err,ll_err)
        output.append((ver,program,b_err,v_err,ll_err,score_err,"PASS"))
        print(ver,program,b_err,v_err,ll_err,score_err,flush=True)
with (r/"Independent_Cox_Recalculation.tsv").open("w",encoding="utf-8",newline="") as f:
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(["Version","Model","Max_abs_coefficient_error","Max_abs_covariance_error","Abs_loglik_error",
                "Abs_efficient_score_P_error","Status"])
    w.writerows(output)

