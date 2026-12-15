"""Describe the locked cohorts without refitting or writing patient-level data."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re

S = Path(__file__).resolve().parents[1]
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def write(p,keys,records):
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.writer(f,delimiter='\t',lineterminator='\n')
        w.writerow(keys)
        w.writerows(records)
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
def index(rr,k):
    d={r[k]:r for r in rr}
    assert len(d)==len(rr) and '' not in d,k
    return d
def intnum(v): return int(float(v))
def q7(v,p):
    v=sorted(v)
    j=(len(v)-1)*p
    i=math.floor(j)
    return (1-(j-i))*v[i]+(j-i)*v[min(i+1,len(v)-1)]
def iqr(v): return f'{q7(v,.5):.1f} ({q7(v,.25):.1f}–{q7(v,.75):.1f})'
def cp(k,n): return f'{k:,} ({100*k/n:.1f}%)'
def normalized_stage(token):
    token=token.strip()
    if re.fullmatch(r'[0-4](?:\.0+)?',token):
        return str(intnum(token))
    return '(unrecorded or unspecified)'
def go(paths):
    hashes={k:sha(p) for k,p in paths.items()}
    assert hashes['metabric_stage']=='ada4a9e3f2c7e61b57ea1444cbad4aaa33065587bd24a8aa2eeb21d582b7ddc7'
    assert hashes['scanb_stage']=='640dbf1f38131b231ff28cf5fa9081eb9ed85fcd836bbf670e790629d4fb7565'
    met=index(rows(paths['metabric_patients']),'patient')
    scn=index(rows(paths['scanb_patients']),'patient')
    mraw=index(rows(paths['metabric_stage']),'METABRIC.ID')
    sraw=index(rows(paths['scanb_stage']),'PatientName')
    assert len(met)==786 and len(scn)==3907 and set(met)<=mraw.keys() and set(scn)<=sraw.keys()
    m=list(met.values())
    s=list(scn.values())
    ms=Counter(normalized_stage(mraw[k]['Stage']) for k in met)
    ss=Counter(normalized_stage(sraw[k]['tnm_ClinicalStage']) for k in scn)
    assert sum(ss[v] for v in ('1','2','3'))==sum(intnum(r['knownStage']) for r in s)==3682
    assert set(ms)=={'1','2','3'} and [ms[v] for v in ('1','2','3')]==[194,531,61]
    assert all(intnum(r['year'])==intnum(sraw[k]['dxYear']) for k,r in scn.items())
    for k,r in scn.items():
        lookup=sraw[k]
        assert lookup['treatGroup']==('ChemoEndo' if intnum(r['chemoDoc']) else 'Endo')
        assert intnum(r['nodeBin'])==int(lookup['NodeStatus']=='NodePositive')
        assert intnum(r['grade'])==int(lookup['NHG'].removeprefix('Grade'))
    rf=rows(S/'06_Source_Data/Clinical_Risk_Set_Verification.tsv')
    def summary(rr,cr=False):
        t='crtime' if cr else 'follow'
        e='crstatus' if cr else 'dr'
        return (len(rr),sum(0<float(r[t])<=1826.25 and intnum(r[e])==1 for r in rr),
                sum(1826.25<float(r[t])<=3652.5 and intnum(r[e])==1 for r in rr),
                sum(float(r[t])>1826.25 for r in rr),sum(float(r[t])>3652.5 for r in rr))
    windows={}
    for lab,rr in [('METABRIC full',m),('2026 full',s)]:
        windows[lab]=[]
        for j,w in enumerate(('Author observation','Adjudicated competing-risk window')):
            r=next(r for r in rf if r['Cohort_subset']==lab and r['Window']==w)
            a=summary(rr,bool(j))
            assert a==tuple(int(r[k]) for k in ('N','Early_DR','Late_DR','Observed_after_5y','Observed_after_10y')),(lab,w,a)
            windows[lab].append(a)
    for rr,k,n in [(m,'pam',559),(s,'pam',3907),(s,'rorbin',3907)]:
        assert sum(bool(r[k]) for r in rr)==n
    assert sum(intnum(r['nodeBin']) for r in m)==447 and sum(intnum(r['chemoDoc']) for r in m)==68
    assert mraw and all(mraw[k]['HT']=='TMX' for k in met) or mraw and all('TAM' in mraw[k]['HT'].upper() for k in met),Counter(mraw[k]['HT'] for k in met)
    def count(rr,k,v): return cp(sum(intnum(r[k])==v for r in rr),len(rr))
    def y(rr):
        yy=[intnum(r['year']) for r in rr]
        return f'{min(yy)}–{max(yy)}'
    na='—'
    lines=[]
    def add(k,mv,sv,source,note): lines.append((k,mv,sv,source,note))
    add('Patients in primary model','786','3,907','C1 frozen cohorts','One unique patient per row')
    add('Diagnosis/reference calendar year, range',y(m),y(s),'C1 year; source calendar variables','Follow-up origin is not inferred from calendar year')
    add('Age, years, median (IQR)',iqr([float(r['age10'])*10 for r in m]),na,'C1 age10; METABRIC exact age','SCAN-B publishes age bands')
    add('Five-year age-band upper label, median (IQR)',na,iqr([float(r['age10'])*10+65 for r in s]),'C1 age10 and SCAN-B coding','Ordinal band upper labels, not individual ages')
    add('Tumor diameter, mm, median (IQR)',iqr([float(r['size10'])*10 for r in m]),iqr([float(r['size10'])*10 for r in s]),'C1 size10','Multiply by 10 to display mm')
    for key,i in [('Node-negative',0),('Node-positive',1)]:
        add(key,count(m,'nodeBin',i),count(s,'nodeBin',i),'C1 nodeBin','METABRIC derived from positive node count; SCAN-B supplied binary nodes')
    for i in [1,2,3]:
        add(f'Histological grade {i}',count(m,'grade',i),count(s,'grade',i),'C1 grade','Source classification')
    for i,a in zip(('1','2','3','4','0'),('I','II','III','IV','0')):
        if i in ('1','2','3') or ms[i]+ss[i]:
            add(f'Source stage {a}',cp(ms[i],len(m)),cp(ss[i],len(s)),'S5 Stage / 2026 tnm_ClinicalStage','Denominator all cohort patients; cohort-specific staging variables')
    if ss['(unrecorded or unspecified)']:
        add('Stage unrecorded or unspecified',cp(ms['(unrecorded or unspecified)'],len(m)),cp(ss['(unrecorded or unspecified)'],len(s)),'S5 Stage / 2026 tnm_ClinicalStage','Unknown or unavailable stage codes')
    add('Tamoxifen recorded',cp(786,786),na,'METABRIC S5 HT','Drug-specific field not available as a common exposure')
    add('Endocrine treatment group, Endo',na,count(s,'chemoDoc',0),'SCAN-B 2026 treatGroup','Treatment records can include planned and reported treatment')
    add('Endocrine plus chemotherapy group, ChemoEndo',na,count(s,'chemoDoc',1),'SCAN-B 2026 treatGroup','Treatment records can include planned and reported treatment')
    add('Chemotherapy regimen documented',count(m,'chemoDoc',1),na,'METABRIC C1 chemoDoc','Documented regimen; SCAN-B chemotherapy represented by treatment group')
    add('Chemotherapy regimen recorded as NO/NA',count(m,'chemoDoc',0),na,'METABRIC C1 chemoDoc','Absent or uncertain documentation')
    for k,i in [('Distant recurrence, 0–5 years',1),('Distant recurrence, 5–10 years',2),
                ('Observed beyond 5 years, primary window',3),('Observed beyond 10 years, primary window',4)]:
        add(k,f"{windows['METABRIC full'][0][i]:,}",f"{windows['2026 full'][0][i]:,}",'C1 risk sets; author observation','Observed beyond is strict > follow-up boundary')
    for i in (3,4):
        add(f"Observed beyond {5 if i==3 else 10} years, competing-risk window",f"{windows['METABRIC full'][1][i]:,}",f"{windows['2026 full'][1][i]:,}",'C1 risk sets; adjudicated window','SCAN-B uses common DRFI and OS window')
    add('PAM50 subtype available',cp(559,786),cp(3907,3907),'C1 pam','Source PAM50 or author single-sample subtype; exploratory cross-platform comparison')
    add('SSP-ROR available',na,cp(3907,3907),'C1 rorbin','Research ordered bins, SCAN-B only')
    write(S/'06_Source_Data'/'Table1_Baseline_Characteristics.tsv',['Characteristic','METABRIC','SCAN-B 2026'],[r[:3] for r in lines])
    write(S/'10_QC_Reports'/'Updated_Baseline_Table_QC.tsv',['Characteristic','METABRIC','SCAN-B 2026','Read-only source','Interpretation'],lines)
    write(S/'10_QC_Reports'/'Baseline_Input_Hashes.tsv',['Input_role','Source_basename','SHA256','Privacy'],[(k,p.name,hashes[k],'Input held separately; aggregate-only package') for k,p in paths.items()])
    print(len(lines),'baseline characteristics emitted; verified 786/3907 and both windows. Stage aggregate:',ms,ss)

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('config',type=Path)
    p=ap.parse_args().config.resolve()
    go({k:(p.parent/v).resolve() for k,v in json.loads(p.read_text(encoding='utf-8-sig')).items()})

