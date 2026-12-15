"""Redraw approved aggregate results. This program does not fit statistical models."""
import argparse
import csv
from pathlib import Path
from collections import defaultdict
import hashlib

S = Path(__file__).resolve().parents[1]
src = S/'06_Source_Data'
qc = S/'10_QC_Reports'
edit = S/'09_Figure_Editing_Files'
out = S/'03_Main_Figures'
supp = S/'04_Supplementary_Information'/'Figures'
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--figure-1-only',action='store_true',help='Export the updated Figure 1 only')
parser.add_argument('--check-inputs', action='store_true', help='Validate available frozen figure inputs and exit')
opts=parser.parse_args()
with (S / 'FIGURE_INPUTS.tsv').open(encoding='utf-8', newline='') as input_file:
    input_spec = list(csv.DictReader(input_file, delimiter='\t'))
if opts.figure_1_only:
    input_spec = [item for item in input_spec if item['Path'] in (
        '06_Source_Data/Figure_Display_Labels.tsv', '10_QC_Reports/Final_Result_Master_Table.tsv')]

unavailable = []
for item in input_spec:
    path = S / item['Path']
    if not path.is_file():
        unavailable.append('missing: ' + item['Path'])
        continue
    with path.open('rb') as handle:
        observed = hashlib.file_digest(handle, 'sha256').hexdigest()
    if observed != item['SHA256']:
        unavailable.append('checksum mismatch: ' + item['Path'])
if unavailable:
    parser.exit(2, 'Required figure inputs are unavailable or differ from the frozen references.\n'
                + '\n'.join(unavailable) + '\nSee DATA_ACQUISITION_GUIDE.md.\n')
if opts.check_inputs:
    print(f'Validated {len(input_spec)} frozen figure inputs.')
    raise SystemExit(0)
with (src / 'Figure_Display_Labels.tsv').open(encoding='utf-8', newline='') as handle:
    display_labels = {row['Key']: row['Text'] for row in csv.DictReader(handle, delimiter='\t')}
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from PIL import Image
from matplotlib.ticker import FixedLocator, FixedFormatter, PercentFormatter, NullLocator

for fmt in ('PDF','SVG','TIFF','PNG'):
    (out/fmt).mkdir(parents=True,exist_ok=True)
supp.mkdir(parents=True,exist_ok=True)
cfg = dict((k.strip(),v.strip().strip('"')) for k,v in (x.split(':',1) for x in (edit/'figure_style_config.yml').read_text().splitlines()))
blue,rust,teal,grey,ink,light = [cfg[k] for k in ['grade_1_2','grade_3','molecular_adjusted','clinical','text','auxiliary']]
mpl.rcParams.update({'font.family': ['Arial','DejaVu Sans'], 'font.size':8.25,'axes.labelsize':8.25,'axes.titlesize':9.3,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'axes.edgecolor':'#72808A','text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'xtick.labelsize':8,'ytick.labelsize':8,'xtick.major.size':3,'ytick.major.size':3,'pdf.fonttype':42,'svg.fonttype':'none','savefig.facecolor':'white','lines.linewidth':1.25})
def read(name):
    p=(qc if name=='Final_Result_Master_Table' else src)/f'{name}.tsv'
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def num(r,k):
    t=r.get(k,'')
    return float(t) if t and t not in {'NA','NaN'} else np.nan
def fig(height):
    return plt.figure(figsize=(180/25.4,height/25.4), facecolor='white')
def axes(f, box, name, title):
    a=f.add_axes(box)
    a.annotate(name,(0,1),xycoords='axes fraction',xytext=(-6,7),textcoords='offset points',ha='right',va='bottom',weight='bold',fontsize=10.5)
    a.set_title(title,loc='left',pad=7)
    return a
def save(f,n):
    main=isinstance(n,int)
    name=f'Figure_{n}' if main else f'Supplementary_Figure_{n[1:]}'
    for fmt in ('pdf','svg','tiff','png'):
        target=(out/fmt.upper() if main else supp)/f'{name}.{fmt}'
        kw={'pil_kwargs':{'compression':'tiff_lzw'}} if fmt=='tiff' else {}
        f.savefig(target,dpi=600 if fmt=='tiff' else 320,**kw)
        if fmt=='tiff':
            with Image.open(target) as m:
                rgb=m.convert('RGB')
            rgb.save(target,dpi=(600,600),compression='tiff_lzw')
    plt.close(f)
def dot(a,y,r,col,shape,keys=('HR','CI_low','CI_high')):
    est,lo,hi=(num(r,k) for k in keys)
    if np.isfinite([est,lo,hi]).all():
        a.errorbar(est,y,xerr=[[est-lo],[hi-est]],fmt=shape,color=col,
                   markersize=5,elinewidth=1.15,capsize=2.2,zorder=3)
    return est,lo,hi
def forest(a, rr, limits, ticks, xlabel, text_right=True):
    a.set_xscale('log')
    a.set_xlim(*limits)
    a.xaxis.set_major_locator(FixedLocator(ticks))
    a.xaxis.set_major_formatter(FixedFormatter([f'{x:g}' for x in ticks]))
    a.xaxis.set_minor_locator(NullLocator())
    a.axvline(1,color='#77848B',linestyle='--',lw=.85)
    a.set_ylim(-.65,len(rr)-.35)
    a.set_yticks([])
    a.spines['left'].set_visible(False)
    a.set_xlabel(xlabel)
    for i,(label,row,color,shape,keys) in enumerate(rr):
        y=len(rr)-i-1
        if i%2==0:
            a.axhspan(y-.49,y+.49,fc=light,alpha=.46,zorder=-2)
        a.text(-.025,y,label,ha='right',va='center',transform=a.get_yaxis_transform())
        e,lo,hi=dot(a,y,row,color,shape,keys)
        if text_right:
            val=f'{e:.2f} ({lo:.2f}–{hi:.2f})' if np.isfinite(e) else 'Not estimable'
            if label=='Model D ÷ Model B': val=f'{e:.4f} ({lo:.4f}–{hi:.4f})'
            a.text(1.045,y,val,transform=a.get_yaxis_transform(),ha='left',va='center',fontsize=8)
def stage(label,row,color=grey,shape='o',keys=('HR','CI_low','CI_high')):
    return label,row,color,shape,keys
def quiet(a):
    a.axis('off')
def label(a,x,y,t,**kw):
    a.text(x,y,t,transform=a.transAxes,**kw)
master=read('Final_Result_Master_Table')
by={k:[r for r in master if r['Model_key']==k] for k in ('MET','B','D','D/B')}
mk=('Estimate','CI_low','CI_high')
def ms(group,i,t,color,shape):
    return stage(t,by[group][i],color,shape,mk)

f=fig(168)
a=axes(f,[.085,.58,.84,.339],'a','Cohort selection and ten-year distant events')
quiet(a)
def box(a,x,y,w,h,txt,edge='#83939F',fill='white',weight='normal',size=8.3):
    p=FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.007,rounding_size=0.022',
                     linewidth=.72,edgecolor=edge,facecolor=fill,transform=a.transAxes)
    a.add_patch(p)
    label(a,x+w/2,y+h/2,txt,ha='center',va='center',weight=weight,fontsize=size)
def arrow(a,x,y,ex,ey):
    a.annotate('',(ex,ey),(x,y),xycoords='axes fraction',textcoords='axes fraction',
               arrowprops={'arrowstyle':'-|>','lw':.8,'color':'#83939F','shrinkA':0,'shrinkB':0})
for x,name,up,drop,down in [
 (.02,'METABRIC',display_labels["metabric_clinical_candidates"],display_labels["metabric_exclusion"],display_labels["metabric_primary_cohort"]),
 (.52,'SCAN-B 2026',display_labels["scanb_screening"],display_labels["scanb_exclusion"],display_labels["scanb_primary_cohort"])]:
    label(a,x+.23,.955,name,ha='center',weight='bold',fontsize=10)
    box(a,x,.70,.46,.16,up)
    spine=x+.120
    arrow(a,spine,.692,spine,.352)
    box(a,x+.211,.437,.249,.189,drop,
        edge='#CAD3DA',fill='#F3F6F8',size=7.9)
    arrow(a,spine,.531,x+.204,.531)
    box(a,x,.135,.46,.21,down,edge='#456477',fill=light,weight='bold')
label(a,.50,.008,display_labels["combined_cohort"],ha='center',va='bottom',weight='bold',fontsize=9.3)

a=axes(f,[.085,.33,.84,.16],'b','Fixed follow-up windows')
quiet(a)
a.plot([.09,.51],[.57,.57],color='#355C7D',lw=2.2,transform=a.transAxes)
a.plot([.51,.93],[.57,.57],color='#355C7D',lw=2.2,ls='--',transform=a.transAxes)
for x,txt in [(.09,'Time origin'),(.51,'5 years'),(.93,'10 years')]:
    a.plot([x,x],[.46,.65],lw=.85,color=ink,transform=a.transAxes)
    label(a,x,.29,txt,ha='center',weight='bold')
label(a,.30,.76,'Early window',ha='center')
label(a,.72,.76,'Late window',ha='center')
label(a,.045,.0,'METABRIC: initial-disease anchor',ha='left')
label(a,.96,.0,'SCAN-B: registry diagnosis',ha='right')

a=axes(f,[.085,.065,.84,.16],'c','Scope of adjustment')
quiet(a)
for x,title,details,col in [
    (.014,'Clinical models',display_labels["clinical_models_detail"],grey),
    (.35,'PAM50 adjustment',display_labels["pam50_models_detail"],grey),
    (.686,'SSP-ROR adjustment',display_labels["ror_models_detail"],teal)]:
    box(a,x,.02,.303,.80,'',edge=col,fill='#F8FAFC')
    label(a,x+.1515,.661,title,ha='center',va='center',weight='bold',color=ink,fontsize=9)
    label(a,x+.1515,.32,details,ha='center',va='center',linespacing=1.45)
save(f,1)
if opts.figure_1_only:
    raise SystemExit(0)

curves=read('Competing_Risk_Curves_Quarter_Year')
risk=read('Competing_Risk_Number_At_Risk')
f=fig(194)
for j,(cohort,lm) in enumerate([('METABRIC','0'),('SCAN-B 2026','0'),('METABRIC','5'),('SCAN-B 2026','5')]):
    x=[.136,.607][j%2]
    y=[.664,.201][j//2]
    a=axes(f,[x,y,.338,.231],'abcd'[j],cohort)
    ticks=[0,1,2,3,4,5]
    for i,(grade,c,ls) in enumerate([('Grade 1-2',blue,'-'),('Grade 3',rust,'--')]):
        rr=[r for r in curves if (r['Cohort'],r['Landmark_year'],r['Grade'])==(cohort,lm,grade)]
        tt=[num(r,'Elapsed_year') for r in rr]
        a.step(tt,[num(r,'DR_CIF') for r in rr],where='post',c=c,ls=ls,label=grade)
        a.fill_between(tt,[num(r,'DR_low') for r in rr],[num(r,'DR_high') for r in rr],step='post',color=c,alpha=.14,lw=0)
        label(a,-.086,-.43-i*.114,'1–2' if i==0 else '3',color=c,ha='right',va='center',weight='bold')
        rrisk={round(num(r,'Diagnosis_year')-int(lm),8):r['At_risk_before'] for r in risk if (r['Cohort'],r['Landmark_year'],r['Grade'])==(cohort,lm,grade)}
        for t in ticks:
            a.text(t,-.43-i*.114,rrisk[t],transform=a.get_xaxis_transform(),ha='center',va='center',fontsize=8,color=c)
    a.set_xlim(ticks[0],ticks[-1])
    a.set_ylim(0,.25 if lm=='0' else .205)
    a.set_yticks([0,.05,.10,.15,.20,.25] if lm=='0' else [0,.05,.10,.15,.20])
    a.yaxis.set_major_formatter(PercentFormatter(1,0))
    a.set_xticks(ticks)
    a.set_xlabel(('Years from initial-disease anchor' if cohort=='METABRIC' else 'Years from registry diagnosis') if lm=='0' else 'Years since the 5-year landmark')
    if j%2==0:
        a.set_ylabel('Distant recurrence probability')
    label(a,0,-.315,'Number at risk',weight='bold',fontsize=8)
    if j==0:
        a.legend(handles=[Line2D([0],[0],color=blue,ls='-',label='Grades 1–2'), Line2D([0],[0],color=rust,ls='--',label='Grade 3')],loc='upper left',frameon=False,fontsize=8,handlelength=2)
f.text(.136,.033,'Aalen–Johansen estimates with death as a competing event. Steps display the archived quarterly grid.',fontsize=8)
save(f,2)

f=fig(180)
a=axes(f,[.28,.725,.47,.17],'a','Period-specific associations')
forest(a,[ms('MET',0,'METABRIC  0–5 y',blue,'o'),ms('MET',1,'METABRIC  5–10 y',blue,'s'),
          ms('B',0,'SCAN-B  0–5 y',teal,'o'),ms('B',1,'SCAN-B  5–10 y',teal,'s')],(.45,5.5),[.5,1,2,4],'Hazard ratio (95% CI)')
a=axes(f,[.28,.48,.47,.13],'b','Direct time-interaction contrasts')
forest(a,[ms('MET',2,'METABRIC',blue,'o'),ms('B',2,'SCAN-B 2026',teal,'D')],(.14,1.2),[.15,.25,.5,1],'Late-to-early HR ratio (95% CI)')
a=axes(f,[.134,.153,.78,.215],'c','Continuous-time sensitivity in SCAN-B 2026')
cr=[r for r in read('Continuous_Time_Grade_Effects') if r['Type']=='Pointwise']
x=np.array([num(r,'Year') for r in cr])
a.fill_between(x,[num(r,'CI_low') for r in cr],[num(r,'CI_high') for r in cr],color=teal,alpha=.16)
a.plot(x,[num(r,'HR') for r in cr],color=teal)
a.axhline(1,color='#77848B',ls='--',lw=.85)
a.axvline(5,color='#77848B',ls=':',lw=1)
a.set_yscale('log')
a.yaxis.set_major_locator(FixedLocator([.5,1,2,5,10]))
a.yaxis.set_major_formatter(FixedFormatter(['0.5','1','2','5','10']))
a.yaxis.set_minor_locator(NullLocator())
a.set_ylabel('Grade 3 HR (95% CI)')
a.set_xlim(.245,9.52)
a.set_xlabel('Years from registry diagnosis')
a.set_xticks([1,3,5,7,9])
for y,field,text in [(-.41,'At_risk_just_before','At risk'),(-.54,'Events_in_preceding_0p25y','Events¹')]:
    label(a,-.025,y,text,va='center',ha='right')
    for t in [1,3,5,7,9]:
        d=next(r for r in cr if num(r,'Year')==t)
        a.text(t,y,d[field],transform=a.get_xaxis_transform(),ha='center',va='center',fontsize=8)
f.text(.10,.013,'¹ Events in the preceding quarter year. Shading gives 95% pointwise confidence intervals.',fontsize=8)
save(f,3)

f=fig(168)
a=axes(f,[.285,.68,.46,.235],'a',display_labels["grade_panel_title"])
rr=[]
for i,lab in enumerate(['0–5 years','5–10 years','Late-to-early']):
    rr.extend([ms('B',i,f'{lab}  B · Clinical',grey,'o'),ms('D',i,f'{lab}  D · + SSP-ROR',teal,'D')])
forest(a,rr,(.2,4.5),[.25,.5,1,2,4],'HR or late-to-early HR ratio (95% CI)')
label(a,.02,-.32,display_labels["grade_p_value"],color=teal,weight='bold')
a=axes(f,[.126,.34,.79,.19],'b','Paired bootstrap of the interaction change')
vals=[num(r,'Change_log_Interaction') for r in read('Grade_Bootstrap_Draws_No_ID')]
assert len(vals)==2000 and np.isfinite(vals).all()
a.hist(vals,bins=32,color=teal,edgecolor='white',lw=.45)
a.axvline(0,color=ink,ls='--',lw=.9)
rt=next(r for r in read('Grade_Effect_Change_Bootstrap') if r['Contrast']=='Interaction')
a.axvline(num(rt,'Change_log'),color=rust,lw=1.1)
a.set_xlabel('Change in log late-to-early HR ratio (D minus B)')
a.set_ylabel('Replicates')
label(a,.98,.92,display_labels["validated_bootstrap"],ha='right',va='top')
a=axes(f,[.25,.102,.50,.117],'c','Paired change on the ratio scale')
forest(a,[stage('Model D ÷ Model B',by['D/B'][2],teal,'D',mk)],(.925,1.026),[.94,.96,.98,1,1.02],'Ratio of late-to-early HR ratios (D ÷ B)')
a.text(1.045,0.19,'95% bootstrap CI',transform=a.get_yaxis_transform(),fontsize=8)
save(f,4)

sens=read('Sensitivity_Analysis_Results')
def pick(cohort,model):
    found=[r for r in sens if r['Cohort']==cohort and r['Model']==model and r['Contrast']=='Late/early interaction' and ('cluster' in r['Variance'].lower() or 'robust' in r['Variance'].lower())]
    return found[0]
def sens_row(model,alias=None,cohort='SCAN-B 2026',col=teal):
    return stage(alias or model,pick(cohort,model),col,'D' if col==teal else 'o')
f=fig(183)
a=axes(f,[.34,.707,.42,.191],'a','Exploratory PAM50 adjustment')
forest(a,[sens_row(display_labels["pam50_clinical_model_key"],'METABRIC  Clinical','METABRIC',grey),
          sens_row(display_labels["pam50_adjusted_model_key"],'METABRIC  + PAM50','METABRIC'),
          sens_row('B','SCAN-B  Clinical',col=grey),
          sens_row('PAM50-adjusted','SCAN-B  + PAM50')],(.095,1.21),[.1,.25,.5,1],'Late-to-early HR ratio (95% CI)')
a=axes(f,[.34,.359,.42,.239],'b','SCAN-B 2026 robustness')
forest(a,[sens_row('D','Primary + SSP-ROR'),sens_row('Clinical covariates x late','Clinical covariates × late'),
          sens_row('Hospital strata','Hospital stratification'),sens_row('Diagnosis years 2011-2017','2011–2017 diagnoses'),
          sens_row('Surgical specimens'),sens_row('SSP-ROR spline','SSP-ROR spline')],(.095,1.21),[.1,.25,.5,1],'Late-to-early HR ratio (95% CI)')
a=axes(f,[.34,.115,.42,.132],'c','Author test subset and same-source release')
forest(a,[sens_row('Author Test.set TRUE','2026 author test subset'),
          sens_row('D (SSP-ROR)','2022  + SSP-ROR','SCAN-B 2022'),
          sens_row('D (NCN-ROR)','2022  + NCN-ROR','SCAN-B 2022')],(.095,1.21),[.1,.25,.5,1],'Late-to-early HR ratio (95% CI)')
save(f,5)

f=fig(91)
a=axes(f,[.12,.24,.77,.60],'a','Analysis coverage and documented exclusions')
quiet(a)
for x,title,rows in [(.0,'METABRIC',[display_labels["metabric_candidate_label"],display_labels["metabric_exclusion_label"],display_labels["metabric_complete_label"],display_labels["metabric_rna_label"]]),
                    (.51,'SCAN-B 2026',[display_labels["scanb_screening"],display_labels["scanb_missing_label"],display_labels["scanb_primary_label"],display_labels["scanb_surgical_label"]])]:
    label(a,x,.86,title,weight='bold',fontsize=10)
    for j,t in enumerate(rows): label(a,x,.65-j*.16,t)
save(f,'S1')

f=fig(180)
dr=read('METABRIC_PAM50_Selection_SMD')
a=axes(f,[.39,.53,.52,.365],'a','PAM50 availability in METABRIC')
a.axvspan(-.1,.1,color=light,zorder=-5)
a.axvline(0,color='#77848B',lw=.8)
a.plot([num(r,'SMD_present_minus_absent') for r in dr],list(range(len(dr))),ls='none',marker='o',color=teal,ms=4)
a.set_yticks(range(len(dr)),[r['Characteristic'] for r in dr],fontsize=8)
a.invert_yaxis()
a.set_xlabel('Standardized mean difference (available minus unavailable)')
a=axes(f,[.155,.126,.76,.267],'b','Missing DRFI by diagnosis year in SCAN-B')
drfi=[r for r in read('SCANB_DRFI_Missingness_Audit') if r['Section']=='Availability by stratum' and r['Variable_or_reason']=='Diagnosis year']
a.bar([int(r['Level']) for r in drfi],[num(r,'Valid_mean_or_stratum_missing_rate') for r in drfi],color=grey,width=.68)
a.set_xticks([int(r['Level']) for r in drfi], [r['Level'][2:] for r in drfi])
a.set_xlabel('Diagnosis year (20xx)')
a.set_ylabel('DRFI missing')
a.yaxis.set_major_formatter(PercentFormatter(1,0))
a.set_ylim(0,1.02)
save(f,'S2')

f=fig(117)
diagn=read('Model_Diagnostics')
filtered=[r for r in diagn if r.get('Program')=='SCAN-B 2026' and r.get('Model')=='D' and 'schoenfeld' in r.get('Check','').lower() and np.isfinite(num(r,'P'))]
a=axes(f,[.32,.24,.52,.56],'a','Schoenfeld residual diagnostics for Model D')
if filtered:
    yy=np.arange(len(filtered))
    raw=np.array([num(r,'P') for r in filtered])
    a.barh(yy,-np.log10(raw),color=grey,height=.56)
    a.set_yticks(yy,[r['Term'] for r in filtered])
    a.invert_yaxis()
    a.axvline(-np.log10(.05),color=ink,ls='--',lw=.8)
    a.set_xlabel('−log₁₀ diagnostic P value')
else:
    quiet(a)
    label(a,0,.6,'See the complete frozen model diagnostics table.')
save(f,'S3')

f=fig(159)
a=axes(f,[.37,.13,.43,.77],'a','All reported grade interactions in SCAN-B')
s=[r for r in sens if r['Contrast']=='Late/early interaction' and r['Cohort'] in ('SCAN-B 2026','SCAN-B 2022') and ('cluster' in r['Variance'].lower() or 'robust' in r['Variance'].lower())]
forest(a,[stage(('2022  ' if r['Cohort'].endswith('2022') else '')+r['Model'],r,teal if r['Cohort'].endswith('2026') else grey,'D' if r['Cohort'].endswith('2026') else 'o') for r in s],(.08,1.36),[.1,.25,.5,1],'Late-to-early HR ratio (95% CI)')
save(f,'S4')

metp=read('Historical_METABRIC_Four_Programs')
scnp=read('Historical_SCANB_Four_Programs_Holm')
emt=read('Historical_EMT_PI3K_Results')
f=fig(142)
a=axes(f,[.37,.135,.40,.76],'a','Exploratory molecular program time interactions')
names=[('E2F','E2F_TARGETS'),('G2M','G2M_CHECKPOINT'),('Estrogen early','ESTROGEN_RESPONSE_EARLY'),('Estrogen late','ESTROGEN_RESPONSE_LATE')]
rows=[]
for text,stem in names:
    m=next(r for r in metp if r['Program']=='HALLMARK_'+stem and r['Estimand']=='Program late/early HR ratio')
    n=next(r for r in scnp if r['Program']==text.replace(' ','_') and r['Version']=='2026')
    rows.append(stage('METABRIC  '+text,m,blue,'o',('Exp_estimate','Wald_CI_low','Wald_CI_high')))
    rows.append(stage('SCAN-B  '+text,n,teal,'D'))
for text in ('EMT','PI3K'):
    r=next(r for r in emt if r['Program']==text and r['Variance']=='model')
    rows.append(stage('METABRIC  '+text,r,blue,'o'))
forest(a,rows,(.37,2.4),[.4,.6,1,1.5,2],'Late-to-early HR ratio per SD (95% CI)')
save(f,'S5')

common_path=src/'Secondary_Common_Association_Results.tsv'
if common_path.exists():
    rr=read('Secondary_Common_Association_Results')
    rr=[r for r in rr if r.get('Program','').startswith('Estrogen') and r.get('Version','2026')=='2026']
    rr=[r for r in rr if {'HR','CI_low','CI_high'}<=r.keys() and np.isfinite(num(r,'HR'))]
else:
    rr=[]
if rr:
    f=fig(72)
    a=axes(f,[.34,.25,.42,.55],'a','General prognostic associations in SCAN-B 2026')
    lo=min(.4,*[num(r,'CI_low')*.94 for r in rr])
    hi=max(1.2,*[num(r,'CI_high')*1.06 for r in rr])
    forest(a,[stage(r['Program'].replace('_',' '),r,teal,'D') for r in rr],(lo,hi),[.5,.75,1],'Common hazard ratio per SD (95% CI)')
    save(f,'S6')
print('Rendered five main figures and',len(list(supp.glob('*.pdf'))),'supplementary figures.')
