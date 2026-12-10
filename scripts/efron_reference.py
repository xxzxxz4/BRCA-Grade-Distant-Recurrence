import math
from collections import defaultdict

year=365.25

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

