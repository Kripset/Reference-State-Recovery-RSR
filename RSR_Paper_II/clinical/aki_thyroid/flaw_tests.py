#!/usr/bin/env python3
import os, sys
# Usage: python3 flaw_tests.py MEDS_DIR OUT_DIR   (MEDS_DIR = MIMIC-IV demo MEDS 0.0.1, see data/get_mimic_demo_meds.py)
MEDS = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'meds')
OUT = sys.argv[2] if len(sys.argv) > 2 else 'out'
os.makedirs(OUT, exist_ok=True); os.chdir(OUT)

# ── step 1 ──────────────────────────────────────────
import numpy as np, pandas as pd
def setpoint(S, phi): return np.log(np.sqrt(2)*phi*S)/phi, 1/(np.sqrt(2)*phi)
# check the worked example; then same curve with FT4 in ng/dL (c=12.87) and ng/L (c=1.287)
for c,name in [(1,'pmol/L'),(12.87,'ng/dL'),(1.287,'ng/L')]:
    f,t = setpoint(1211, 0.442*c)   # curve in new units: x'=x/c -> phi'=c*phi
    print(f"example, FT4 in {name}: FT4* = {f*c:.2f} pmol/L, TSH* = {t:.3f} mU/L")
# published patient set points (FT4*, TSH*) from Leow & Goede 2014; phi = 1/(sqrt2 TSH*)
pts = {'Fig1 example':(15.0,1.60),'P19':(11.58,1.86),'P11':(14.28,2.00),'P53':(14.7,1.37),'P31':(10.1,2.02),'P68':(15.35,1.45),'P45':(14.0,1.35),'P22':(16.26,1.63),'P20':(14.83,1.05)}
rows=[]
for k,(f,t) in pts.items():
    phi=1/(np.sqrt(2)*t)
    rows.append(dict(case=k, FT4_pmolL=f, TSH=t, phi_per_pmolL=round(phi,3),
        FT4_if_ngdL=round(f+np.log(12.87)/phi,2), TSH_if_ngdL=round(t/12.87,3),
        FT4_if_ngL=round(f+np.log(1.287)/phi,2), TSH_if_ngL=round(t/1.287,2)))
P=pd.DataFrame(rows); print(P.to_string(index=False))
print('ng/dL shift range', (P.FT4_if_ngdL-P.FT4_pmolL).min().round(2), (P.FT4_if_ngdL-P.FT4_pmolL).max().round(2))
print('cases whose ng/dL set point exceeds FT4 upper ref 21 pmol/L:', (P.FT4_if_ngdL>21).sum(), 'of', len(P), '; TSH below 0.34:', (P.TSH_if_ngdL<0.34).sum())
for phi in [0.27,0.30,0.50]: print('phi',phi,'ng/dL shift',round(np.log(12.87)/phi,2),'ng/L shift',round(np.log(1.287)/phi,2))
P.to_csv('thyroid_setpoint_unit_shift.csv', index=False)

# ── A separate Python from here: the variables above aren't in it. This file is missing a cell that ran in this Python session. If you re-run the file, the cells below may give different results ──

# ── step 2 ──────────────────────────────────────────
import pandas as pd, numpy as np, glob
from scipy.optimize import brentq
df = pd.concat([pd.read_parquet(f) for f in glob.glob(os.path.join(MEDS,'data','*','0.parquet'))])
c = df.code.astype(str)
birth = df[c=='MEDS_BIRTH'].set_index('subject_id').time
sex = df[c.str.startswith('GENDER//')].assign(sex=lambda d: d.code.astype(str).str.split('//').str[1]).set_index('subject_id').sex
adm = df[c.str.startswith('HOSPITAL_ADMISSION')][['subject_id','time','hadm_id']].rename(columns={'time':'admit'})
dis = df[c.str.startswith('HOSPITAL_DISCHARGE')][['subject_id','time','hadm_id']].rename(columns={'time':'disch'})
A = adm.merge(dis, on=['subject_id','hadm_id']); A=A[A.hadm_id.notna()]
cr = df[c=='LAB//50912//mg/dL'][['subject_id','time','hadm_id','numeric_value']].rename(columns={'numeric_value':'scr'}).dropna(subset=['scr'])
cr['scr']=cr.scr.astype('float64').round(2)
out = cr[cr.hadm_id.isna()].copy()
out = out[[not ((A[A.subject_id==r.subject_id].admit<=r.time)&(r.time<=A[A.subject_id==r.subject_id].disch)).any() for r in out.itertuples()]]
inh = cr[cr.hadm_id.notna()]
rows=[]
for a in A.itertuples():
    v = inh[inh.hadm_id==a.hadm_id].sort_values('time')
    if len(v)<2: continue
    o = out[(out.subject_id==a.subject_id)&(out.time<=a.admit-pd.Timedelta(days=7))&(out.time>=a.admit-pd.Timedelta(days=365))]
    if not len(o): continue
    rows.append(dict(subject_id=a.subject_id, hadm_id=int(a.hadm_id), admit=a.admit, n_inh=len(v), first=v.scr.iloc[0], peak=v.scr.max(), nadir=v.scr.min(),
                     n_out=len(o), true_base=round(o.scr.median(),3), age=(a.admit-birth[a.subject_id]).days/365.25, female=sex[a.subject_id]=='F'))
T=pd.DataFrame(rows); n=len(T); print('admissions',n,'subjects',T.subject_id.nunique())
def egfr(s, age, f):
    k = 0.7 if f else 0.9; a = -0.241 if f else -0.302
    return 142*min(s/k,1)**a*max(s/k,1)**-1.2*0.9938**age*(1.012 if f else 1)
def scr_at(e, age, f): return brentq(lambda s: egfr(s,age,f)-e, 0.05, 20)
E=1e-9
def stage(b, p):
    r=p/b
    if r>=3-E or (p>=4.0-E and p-b>=0.3-E): return 3
    if r>=2-E: return 2
    if r>=1.5-E or p-b>=0.3-E: return 1
    return 0
T['b75']=[scr_at(75,a,f) for a,f in zip(T.age,T.female)]
T['s_true']=[stage(b,p) for b,p in zip(T.true_base,T.peak)]
for m,col in [('eGFR75','b75'),('first','first'),('nadir','nadir')]: T['s_'+m]=[stage(b,p) for b,p in zip(T[col],T.peak)]
true_aki=T.s_true>0
print('true stages',T.s_true.value_counts().sort_index().to_dict(),'true AKI',int(true_aki.sum()))
st=[];dx=[]
for m in ['eGFR75','first','nadir']:
    d=T['s_'+m]>0; w=T['s_'+m]!=T.s_true
    st.append(dict(baseline=m, stage_wrong=int(w.sum()), stage_wrong_pct=round(100*w.mean(),1), aki_incidence_pct=round(100*d.mean(),1)))
    dx.append(dict(baseline=m, present=int(d.sum()), absent=int((~d).sum()), undetermined=0, false_pos=int((d&~true_aki).sum()), false_neg=int((~d&true_aki).sum()), wrong=int((d!=true_aki).sum())))
sets=[]
for lo_e in [120,90]:
    lo=np.array([scr_at(lo_e,a,f) for a,f in zip(T.age,T.female)])
    for hn,hi in [('nadir',T.nadir.values),('admission',np.maximum(T['first'].values,T.nadir.values)),('peak',T.peak.values)]:
        l=np.minimum(lo,hi)
        smax=np.array([stage(b,p) for b,p in zip(l,T.peak)]); smin=np.array([stage(b,p) for b,p in zip(hi,T.peak)])
        und=smax>smin; cov=(T.s_true.values>=smin)&(T.s_true.values<=smax)
        inside=(T.true_base.values>=l-E)&(T.true_base.values<=hi+E)
        sets.append(dict(floor=f'eGFR{lo_e}', ceiling=hn, stage_undetermined_pct=round(100*und.mean(),1), true_stage_in_set_pct=round(100*cov.mean(),1),
                         true_baseline_in_interval_pct=round(100*inside.mean(),1), single_stage_correct_pct=round(100*(cov&~und).sum()/max((~und).sum(),1),1)))
        pres=smin>0; absn=smax==0; ud=~pres&~absn
        dx.append(dict(baseline=f'set eGFR{lo_e}/{hn}', present=int(pres.sum()), absent=int(absn.sum()), undetermined=int(ud.sum()),
                       false_pos=int((pres&~true_aki).sum()), false_neg=int((absn&true_aki).sum()), wrong=int(((pres&~true_aki)|(absn&true_aki)).sum())))
        if (lo_e,hn)==(120,'peak'): T['dx_widest']=np.where(pres,'present',np.where(absn,'absent','undetermined')); T['und_stage_widest']=und
        if (lo_e,hn)==(120,'nadir'): T['und_stage_120nadir']=und
ST=pd.DataFrame(st); SS=pd.DataFrame(sets); DX=pd.DataFrame(dx)
print(ST.to_string(index=False)); print(SS.to_string(index=False)); print(DX.to_string(index=False))
u=T.dx_widest=='undetermined'
print('widest set: undetermined',int(u.sum()),'true AKI among them',int(true_aki[u].sum()),'; determined',int((~u).sum()))
for m in ['eGFR75','first','nadir']:
    d=T['s_'+m]>0; print(m,'dx wrong among undetermined',int((d!=true_aki)[u].sum()),'; among determined',int((d!=true_aki)[~u].sum()))
d1,d2,d3=(T.s_eGFR75>0),(T.s_first>0),(T.s_nadir>0)
print('three imputations agree on AKI yes/no:',int(((d1==d2)&(d2==d3)).sum()),'of',n,'; eGFR75 vs nadir disagree',int((d1!=d3).sum()))
u2=T.und_stage_120nadir
print('eGFR75 stage wrong among undetermined (120/nadir):',round((T.s_eGFR75!=T.s_true)[u2].mean(),3),int(u2.sum()),'; determined:',round((T.s_eGFR75!=T.s_true)[~u2].mean(),3),int((~u2).sum()))
print('true>nadir',int((T.true_base>T.nadir+E).sum()),'ratio median',round((T.true_base/T.nadir).median(),2),'; true>peak',int((T.true_base>T.peak+E).sum()))
print('median true baseline eGFR', round(np.median([egfr(s,a,f) for s,a,f in zip(T.true_base,T.age,T.female)]),1))
T.to_csv('aki_mimic_demo_per_admission.csv',index=False); SS.to_csv('aki_set_sensitivity.csv',index=False); DX.to_csv('aki_diagnosis_by_baseline.csv',index=False); ST.to_csv('aki_stage_by_imputed_baseline.csv',index=False)

