"""Independent Efron Newton fitting, score/sandwich and AJ point re-evaluation."""
import csv
import math
from pathlib import Path
import sys

import numpy as np

a=Path(sys.argv[1]); r=a/"reports"; p=a/"private"
def read(file):
    with file.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
def save(file,names,rows):
    with file.open("w",encoding="utf8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(names);w.writerows(rows)
ref=read(r/"Full_Model_Coefficients.tsv")
cov=read(r/"Model_Covariance_Matrices.tsv")
tests=read(r/"Primary_Test_Triangulation.tsv")
x=read(p/"SCANB2026_Start_Stop_Private.tsv")
start,stop,e=(np.asarray([float(q[k]) for q in x]) for k in ("start","stop","event"));event=e==1
all_keys=np.unique(np.r_[start,stop])
assert np.min(np.diff(all_keys))>1e-6
_,cluster=np.unique([q["patient"] for q in x],return_inverse=True)

def risk_sets(matrix):
    out=[]
    for t in np.unique(stop[event]):
        ix=np.flatnonzero((start<t)&(stop>=t)); ie=np.flatnonzero((stop==t)&event)
        rx=matrix[ix]; ex=matrix[ie]
        out.append((ix,ie,rx,ex,len(ie),ex.sum(axis=0)))
    return out

def objective(matrix,rs,b,res=False):
    eta=matrix@b;shift=eta.max();w=np.exp(eta-shift)
    sc=np.zeros_like(b);I=np.zeros((len(b),len(b)));ll=0.
    resid=np.zeros_like(matrix) if res else None
    for ix,ie,rx,ex,k,obs in rs:
        rw=w[ix];dw=w[ie];rr=rx*rw[:,None];dd=ex*dw[:,None]
        fraction=np.arange(k)/k
        den=rw.sum()-fraction*dw.sum()
        mean=(rr.sum(axis=0)-fraction[:,None]*dd.sum(axis=0))/den[:,None]
        I+=np.sum(1/den)*(rr.T@rx)-np.sum(fraction/den)*(dd.T@ex)-mean.T@mean
        sc+=obs-mean.sum(axis=0)
        ll+=eta[ie].sum()-np.log(den).sum()-k*shift
        if res:
            # Risk contribution for a patient failing on that day is reduced
            # at each Efron substep; the observed event score is averaged.
            resid[ix]-=rw[:,None]*(rx*np.sum(1/den)-(mean/den[:,None]).sum(axis=0))
            resid[ie]+=dw[:,None]*(ex*np.sum(fraction/den)-(mean*(fraction/den)[:,None]).sum(axis=0))
            resid[ie]+=ex-mean.mean(axis=0)
    return ll,sc,I,resid

def fit(matrix):
    rs=risk_sets(matrix)
    b=np.zeros(matrix.shape[1])
    for _ in range(30):
        ll,s,I,_=objective(matrix,rs,b)
        delta=np.linalg.solve(I,s)
        if np.max(np.abs(delta))<2e-11:break
        b+=delta
    else: raise RuntimeError("Independent Newton failed")
    ll,s,I,res=objective(matrix,rs,b,True)
    d=np.zeros((cluster.max()+1,matrix.shape[1]))
    np.add.at(d,cluster,res)
    assert np.max(np.abs(d.sum(axis=0)-s))<1e-9
    V=np.linalg.inv(I)
    return ll,b,V,V@d.T@d@V,rs

base=["age10","size10","nodes","chemoDoc"]
names={"A":base,"B":base+["g3","lateG3"],"C":base+["ror10"],"D":base+["g3","lateG3","ror10"],
       "D0: constant grade":base+["g3","ror10"]}
out=[];fitted={}
for label,ks in names.items():
    matrix=np.asarray([[float(q[k]) for k in ks] for q in x])
    ll,b,model,sand,rs=fit(matrix)
    fitted[label]=(ll,b,matrix,rs)
    beta={q["Term"]:float(q["Log_effect"]) for q in ref if q["Cohort"]=="SCAN-B 2026" and q["Model"]==label and q["Variance"]=="Model"}
    err=max(abs(b[i]-beta[k]) for i,k in enumerate(ks))
    vc={}
    for typ,V in (("Model",model),("Patient-cluster",sand)):
        vv={(q["Row_term"],q["Column_term"]):float(q["Covariance"]) for q in cov
            if q["Cohort"]=="SCAN-B 2026" and q["Model"]==label and q["Variance"]==typ}
        vc[typ]=max(abs(V[i,j]-vv[k,t]) for i,k in enumerate(ks) for j,t in enumerate(ks))
    refll=next(float(q["Loglik"]) for q in ref if q["Cohort"]=="SCAN-B 2026" and q["Model"]==label)
    lerr=abs(ll-refll)
    assert max(err,lerr,*vc.values())<2e-8,(label,err,lerr,vc)
    out.append((label,err,lerr,vc["Model"],vc["Patient-cluster"],"PASS"))
ll,b,matrix,rs=fitted["D"]
ll0,b0,_,_=fitted["D0: constant grade"]
null=dict(zip(names["D0: constant grade"],b0));init=np.array([null.get(k,0) for k in names["D"]])
_,u,I,_=objective(matrix,rs,init)
interest=names["D"].index("lateG3")
nuis=[i for i in range(len(init)) if i!=interest]
I0=I[interest,interest]-I[interest,nuis]@np.linalg.solve(I[np.ix_(nuis,nuis)],I[nuis,interest])
ue=u[interest]-I[interest,nuis]@np.linalg.solve(I[np.ix_(nuis,nuis)],u[nuis])
p_score=math.erfc(math.sqrt((ue*ue/I0)/2))
p_lrt=math.erfc(math.sqrt(max(0,ll-ll0)))
refp={t["Test"]:float(t["P"]) for t in tests}
assert abs(p_score-refp["Efficient score"])<2e-8 and abs(p_lrt-refp["LRT"])<2e-8
save(r/"Independent_Cox_Audit.tsv",["Model","Max_beta_diff","Loglik_diff","Max_nominal_cov_diff","Max_sandwich_cov_diff","Status"],out)
save(r/"Independent_Score_Audit.tsv",["Test","Independent_P","Reference_P","Abs_difference"],
     [(k,v,refp[k],abs(v-refp[k])) for k,v in (("Efficient score",p_score),("LRT",p_lrt))])

focal={"METABRIC":"METABRIC","SCAN-B 2026":"SCANB2026"}
points=read(r/"Landmark_Competing_Risk_Results.tsv")
cifout=[]
for row in points:
    raw=read(p/(focal[row["Cohort"]]+"_Patient_Private.tsv"))
    entry=float(row["Landmark_year"])*365.25; g=int(row["Grade"]=="Grade 3")
    data=[(float(q["crtime"]),int(q["crstatus"])) for q in raw if int(q["g3"])==g and float(q["crtime"])>entry]
    at=len(data); assert at==int(row["N_start"])
    status={t:[0,0,0] for t,e in data}
    for t,e in data:status[t][e]+=1
    cif1=cif2=0.; s0=1.
    for t,(c,d1,d2) in sorted(status.items()):
        if t>entry+1826.25:break
        cif1+=s0*d1/at;cif2+=s0*d2/at
        s0*=1-(d1+d2)/at;at-=c+d1+d2
    d1=abs(cif1-float(row["DR_CIF"]));d2=abs(cif2-float(row["Death_CIF"]))
    assert max(d1,d2)<1e-12,(row["Cohort"],d1,d2)
    cifout.append((row["Cohort"],row["Landmark_year"],row["Grade"],cif1,cif2,d1,d2,"PASS"))
save(r/"Independent_Competing_Risk_Audit.tsv",["Cohort","Landmark_year","Grade","Recalculated_DR_CIF","Recalculated_death_CIF","DR_abs_error","Death_abs_error","Status"],cifout)
print(len(out),"Efron fits with independent robust score residual covariance;",len(cifout),"independent AJ horizons verified.")

