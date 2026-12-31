#!/usr/bin/env python3
import os, sys
# Usage: python3 aki_routes.py MEDS_DIR OUT_DIR   (MEDS_DIR = MIMIC-IV demo MEDS 0.0.1, see data/get_mimic_demo_meds.py)
MEDS = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'meds')
OUT = sys.argv[2] if len(sys.argv) > 2 else 'out'
os.makedirs(OUT, exist_ok=True); os.chdir(OUT)

# ── step 1 ──────────────────────────────────────────
import pandas as pd, numpy as np, glob
from scipy.optimize import brentq
from scipy.stats import chi2, norm
# ---------- data (same cohort as before) ----------
df = pd.concat([pd.read_parquet(f) for f in glob.glob(os.path.join(MEDS,'data','*','0.parquet'))]); c=df.code.astype(str)
adm = df[c.str.startswith('HOSPITAL_ADMISSION')][['subject_id','time','hadm_id']].rename(columns={'time':'admit'})
dis = df[c.str.startswith('HOSPITAL_DISCHARGE')][['subject_id','time','hadm_id']].rename(columns={'time':'disch'})
A = adm.merge(dis, on=['subject_id','hadm_id']); A=A[A.hadm_id.notna()]
cr = df[c=='LAB//50912//mg/dL'][['subject_id','time','hadm_id','numeric_value']].rename(columns={'numeric_value':'scr'}).dropna(subset=['scr'])
cr['scr']=cr.scr.astype('float64').round(2)
out = cr[cr.hadm_id.isna()].copy()
out = out[[not ((A[A.subject_id==r.subject_id].admit<=r.time)&(r.time<=A[A.subject_id==r.subject_id].disch)).any() for r in out.itertuples()]]
inh = cr[cr.hadm_id.notna()]
T = pd.read_csv('aki_mimic_demo_per_admission.csv', parse_dates=['admit']); n=len(T)
E=1e-9
def egfr(s, age, f):
    k = 0.7 if f else 0.9; a = -0.241 if f else -0.302
    return 142*min(s/k,1)**a*max(s/k,1)**-1.2*0.9938**age*(1.012 if f else 1)
def scr_at(e, age, f): return brentq(lambda s: egfr(s,age,f)-e, 0.05, 20)
def stage(b, p):
    r=p/b
    if r>=3-E or (p>=4.0-E and p-b>=0.3-E): return 3
    if r>=2-E: return 2
    if r>=1.5-E or p-b>=0.3-E: return 1
    return 0
g = np.linspace(np.log(0.2), np.log(8.0), 321)   # psi grid = log baseline (mg/dL)
SIG_A=0.05; ROUND=0.1/np.sqrt(12)                 # my picks: 5% analytic+within-day CV, reporting to 0.1 mg/dL
klist = np.log(2)/np.exp(np.linspace(np.log(4), np.log(168), 40))   # creatinine half-life 4 h to 7 d (my pick)
# ---------- Route 1: own in-hospital kinetics after the peak; asymptote = baseline ----------
def route1(hadm):
    v=inh[inh.hadm_id==hadm].sort_values('time'); y=v.scr.values; t=(v.time-v.time.iloc[0]).dt.total_seconds().values/3600
    ip=int(np.argmax(y)); y=y[ip:]; t=t[ip:]-t[ip]
    if len(y)<3: return np.zeros_like(g), len(y)
    w=1/(np.sqrt(SIG_A**2+(ROUND/y)**2)*y)**2
    B=np.exp(g)[:,None,None]; e=np.exp(-klist[None,:,None]*t[None,None,:])
    rres=y-B*(1-e)                                # minus Cr*e
    Cr=(w*e*rres).sum(-1)/(w*e*e).sum(-1)
    D=(w*(rres-Cr[...,None]*e)**2).sum(-1).min(1)
    return D-D.min(), len(y)
# ---------- Route 2: cohort regression on age and sex, leave one SUBJECT out ----------
subj = T.groupby('subject_id').agg(lb=('true_base',lambda x: np.log(x).mean()), age=('age','mean'), female=('female','first')).reset_index()
def route2(s, age, f):
    o=subj[subj.subject_id!=s]; X=np.column_stack([np.ones(len(o)),(o.age-65)/10,o.female.astype(float)])
    b,*_=np.linalg.lstsq(X,o.lb.values,rcond=None); res=o.lb.values-X@b; sd=res.std(ddof=3)
    return float(np.array([1,(age-65)/10,float(f)])@b), sd**2
# ---------- shared drift from the cohort (Route 2's part in Thm 8.6), leave one subject out ----------
slopes=[]
for s,gg in out.sort_values('time').groupby('subject_id'):
    yrs=(gg.time-gg.time.min()).dt.days.values/365.25
    if yrs.max()>=1 and len(gg)>=2:
        X=np.column_stack([np.ones(len(yrs)),yrs]); b,*_=np.linalg.lstsq(X,np.log(gg.scr.values),rcond=None)
        res=np.log(gg.scr.values)-X@b; s2=max((res**2).sum()/max(len(yrs)-2,1),SIG_A**2) if len(yrs)>2 else 2*SIG_A**2
        slopes.append((s,b[1],s2/((yrs-yrs.mean())**2).sum()))
SL=pd.DataFrame(slopes,columns=['s','b','vb'])
SE_OLD=0.08   # my pick: within-person log-SD of one outpatient value (biological + analytic + rounding)
def drift(s):
    o=SL[SL.s!=s]; wt=1/(o.vb+0.02**2); d=(wt*o.b).sum()/wt.sum(); vd=1/wt.sum()
    sdd2=max(np.var(o.b,ddof=1)-o.vb.median(),0.0); return d, vd, sdd2
# ---------- Route 3: older outpatient record (> 365 d before admission; truth window is 7-365 d) ----------
rng=np.random.default_rng(20261226)
def route3(r, d, vd, sdd2, simulate):
    o=out[(out.subject_id==r.subject_id)&(out.time<r.admit-pd.Timedelta(days=365))]
    if len(o):
        last=o.sort_values('time').iloc[-1]; Y=(r.admit-last.time).days/365.25; lo=np.log(last.scr); src='real'
    elif simulate:
        Y=rng.uniform(1,5); lo=np.log(r.true_base)-(d+rng.normal(0,np.sqrt(sdd2)))*Y+rng.normal(0,SE_OLD); src='simulated'
    else: return None
    return dict(raw=lo, Y=Y, r=lo+d*Y, v=SE_OLD**2+sdd2*Y**2+vd*Y**2, v_raw=SE_OLD**2+sdd2*Y**2, src=src)
def setfrom(D, thr=chi2.ppf(.95,1)):
    ok=g[D<=D.min()+thr]; return np.exp(ok.min()), np.exp(ok.max())
def call(lo, hi, peak):
    if stage(hi,peak)>0: return 'present'
    if stage(lo,peak)==0: return 'absent'
    return 'undetermined'
rows=[]
for r in T.itertuples():
    D1,n1=route1(r.hadm_id); kr,vk=route2(r.subject_id,r.age,r.female); d,vd,sdd2=drift(r.subject_id)
    R=dict(hadm_id=r.hadm_id, subject_id=r.subject_id, peak=r.peak, truth=r.true_base, true_aki=r.s_true>0, n_route1=n1)
    # Route 1 alone
    R['R1_lo'],R['R1_hi']=setfrom(D1); R['R1_pt']=np.exp(g[np.argmin(D1)]) if n1>=3 else np.nan
    curv=np.gradient(np.gradient(D1,g),g)[np.argmin(D1)]/2 if n1>=3 else 0.0; R['I1']=max(curv,0.0)
    # Route 2 alone (cohort-centred, Thm 6.1) - prior tier
    R['R2_pt']=np.exp(kr); R['R2_lo']=np.exp(kr-1.96*np.sqrt(vk)); R['R2_hi']=np.exp(kr+1.96*np.sqrt(vk))
    for tag,sim in [('real',False),('sim',True)]:
        rc=route3(r,d,vd,sdd2,sim)
        if rc is None: continue
        R['rec_src_'+tag]=rc['src']; R['rec_years_'+tag]=rc['Y']
        # Route 3 raw record, no drift correction (not identified without the cohort: Thm 8.2)
        R[f'R3raw_{tag}_lo'],R[f'R3raw_{tag}_hi']=np.exp(rc['raw']-1.96*np.sqrt(rc['v_raw'])),np.exp(rc['raw']+1.96*np.sqrt(rc['v_raw'])); R[f'R3raw_{tag}_pt']=np.exp(rc['raw'])
        # Routes 2+3: record + cohort drift (Thm 8.6)
        R[f'R23_{tag}_lo'],R[f'R23_{tag}_hi']=np.exp(rc['r']-1.96*np.sqrt(rc['v'])),np.exp(rc['r']+1.96*np.sqrt(rc['v'])); R[f'R23_{tag}_pt']=np.exp(rc['r'])
        dr=(g-rc['r'])**2/rc['v']
        # STRICT pooled: Route 1 + record + shared drift (Lemma 8.1 info, Thm 8.6)
        Ds=D1+dr; R[f'STRICT_{tag}_lo'],R[f'STRICT_{tag}_hi']=setfrom(Ds); R[f'STRICT_{tag}_pt']=np.exp(g[np.argmin(Ds)])
        R[f'Ipool_{tag}']=R['I1']+1/rc['v']; R[f'wrec_{tag}']=(1/rc['v'])/R[f'Ipool_{tag}']
        # Q test (Thm 8.4): Route 1 group vs record group
        R[f'Q_{tag}']=(D1+dr).min()-D1.min() if n1>=3 else np.nan
        # PRIOR tier: + cohort prior on psi (Prop 6.3)
        lp=-.5*(D1+dr)-.5*(g-kr)**2/vk; w=np.exp(lp-lp.max()); w/=w.sum(); cdf=np.cumsum(w)
        R[f'PRIOR_{tag}_lo'],R[f'PRIOR_{tag}_hi']=np.exp(g[np.searchsorted(cdf,.025)]),np.exp(g[np.searchsorted(cdf,.975)]); R[f'PRIOR_{tag}_pt']=np.exp((w*g).sum())
    # PRIOR without record: Route 1 + cohort prior
    lp=-.5*D1-.5*(g-kr)**2/vk; w=np.exp(lp-lp.max()); w/=w.sum(); cdf=np.cumsum(w)
    R['PRIOR_norec_lo'],R['PRIOR_norec_hi']=np.exp(g[np.searchsorted(cdf,.025)]),np.exp(g[np.searchsorted(cdf,.975)]); R['PRIOR_norec_pt']=np.exp((w*g).sum())
    # Route 1 alone, bias-aware interval (Cor 8.10): widen by fault bound B on log baseline
    for Bb in (0.10,0.25):
        lo,hi=R['R1_lo'],R['R1_hi']
        R[f'R1bias{int(Bb*100)}_lo'],R[f'R1bias{int(Bb*100)}_hi']=(lo*np.exp(-Bb), hi*np.exp(Bb)) if n1>=3 else (lo,hi)
    rows.append(R)
RR=pd.DataFrame(rows)
RR.to_csv('aki_routes_per_admission.csv',index=False)
print('n',len(RR),'route1 usable (>=3 post-peak pts)',int((RR.n_route1>=3).sum()),'real records',int(RR.rec_src_real.notna().sum()))
print('drift: LOSO mean d (median over admissions)', np.median([drift(s)[0] for s in T.subject_id]).round(4), ' person drift SD', np.sqrt(np.median([drift(s)[2] for s in T.subject_id])).round(4))

# ── step 2 ──────────────────────────────────────────
RR=pd.read_csv('aki_routes_per_admission.csv')
truth=RR.truth.values; peak=RR.peak.values; ta=RR.true_aki.values.astype(bool)
variants=[('Route 1 alone (data)','R1','strict'),('Route 1 bias-aware B=0.10 (Cor 8.10)','R1bias10','strict'),('Route 1 bias-aware B=0.25 (Cor 8.10)','R1bias25','strict'),
 ('Route 3 raw record, no drift','R3raw_real','strict'),('Routes 2+3: record + cohort drift (Thm 8.6)','R23_real','strict'),('STRICT pooled 1+2+3 (Lemma 8.1)','STRICT_real','strict'),
 ('Route 2 cohort alone (Thm 6.1)','R2','prior'),('PRIOR: Route 1 + cohort prior (Prop 6.3)','PRIOR_norec','prior'),('PRIOR: all routes (Prop 6.3)','PRIOR_real','prior'),
 ('Routes 2+3, simulated record where none','R23_sim','strict-sim'),('STRICT pooled, simulated record where none','STRICT_sim','strict-sim'),('PRIOR all, simulated record where none','PRIOR_sim','prior-sim')]
res=[]
for name,k,tier in variants:
    lo=RR[k+'_lo'].values; hi=RR[k+'_hi'].values; m=~np.isnan(lo)
    calls=np.array([call(a,b,p) if mm else 'n/a' for a,b,p,mm in zip(lo,hi,peak,m)])
    pres=calls=='present'; absn=calls=='absent'; und=calls=='undetermined'
    wrong=(pres&~ta)|(absn&ta); cov=(truth>=lo*(1-1e-9))&(truth<=hi*(1+1e-9))
    ptk=k.replace('bias10','').replace('bias25','')+'_pt'
    pe=np.abs(np.log(RR[ptk].values/truth)) if ptk in RR else np.full(len(RR),np.nan)
    ptcall=np.array([stage(b,p)>0 for b,p in zip(RR[ptk].values,peak)]) if ptk in RR else None
    res.append(dict(variant=name,tier=tier,n=int(m.sum()),present=int(pres.sum()),absent=int(absn.sum()),undetermined=int(und.sum()),
        wrong_calls=int(wrong.sum()),baseline_in_set_pct=round(100*cov[m].mean(),1),
        median_abs_log_error=round(np.nanmedian(pe[m]),3) if ptk in RR else np.nan,
        point_dx_wrong=int(((ptcall!=ta)&m&~np.isnan(RR[ptk].values)).sum()) if ptcall is not None else np.nan))
S=pd.DataFrame(res); print(S.to_string(index=False))
# imputation comparators on same subsets
T2=T.set_index('hadm_id').loc[RR.hadm_id]
for nm,col in [('eGFR75','b75'),('first','first'),('nadir','nadir')]:
    pe=np.abs(np.log(T2[col].values/truth)); dx=T2['s_'+nm].values>0
    sub=RR.R23_real_lo.notna().values
    print(f'{nm}: median abs log error all {np.median(pe):.3f}, on real-record subset {np.median(pe[sub]):.3f}; dx wrong all {(dx!=ta).sum()}, on real-record subset {(dx!=ta)[sub].sum()} of {sub.sum()}')
sub=RR.R23_real_lo.notna().values
print('real-record subset: n',sub.sum(),'true AKI',ta[sub].sum(),'subjects',RR.subject_id[sub].nunique())
q=RR.Q_real.dropna(); print('Q test real: n',len(q),'reject at 3.84:',int((q>3.84).sum()))
q=RR.Q_sim.dropna(); print('Q test sim: n',len(q),'reject:',int((q>3.84).sum()))
print('record info share (real) median', RR.wrec_real.median().round(3), '; Route1 info>0', int((RR.I1>0).sum()))
r1=RR.n_route1>=3; print('Route1 bounded both sides:', int(((RR.R1_lo>0.2001)&(RR.R1_hi<7.99)&r1).sum()),'of',int(r1.sum()))
# Route 1 bias: log(R1 point / truth) where usable
b=np.log(RR.R1_pt[r1]/RR.truth[r1]); print('Route1 point bias (median log ratio)', round(b.median(),3), 'IQR', b.quantile([.25,.75]).round(3).tolist())
S.to_csv('aki_routes_summary.csv',index=False)
# per-call breakdown helper for wrong calls in STRICT and PRIOR real
for k in ['STRICT_real','PRIOR_real','R23_real']:
    lo=RR[k+'_lo'];hi=RR[k+'_hi'];m=lo.notna()
    cl=np.array([call(a,b_,p) for a,b_,p in zip(lo[m],hi[m],peak[m])])
    print(k, pd.crosstab(cl, ta[m.values], rownames=['call'], colnames=['true AKI']).to_dict())

# ── step 3 ──────────────────────────────────────────
dg=g[1]-g[0]
# store D1 profiles
D1s={r.hadm_id:route1(r.hadm_id)[0] for r in T.itertuples()}
use=RR.n_route1>=3
RR['delta']=np.where(use, np.log(RR.R1_pt/RR.truth), np.nan)
def offset(s):
    o=RR[(RR.subject_id!=s)&use]; d=o.delta.values
    med=np.median(d); sd=1.4826*np.median(np.abs(d-med)); return med, sd
shifts=np.arange(-200,201)*dg
def correct(D1,dbar,sd):
    # D1c(psi) = min_u D1(psi+dbar+u) + u^2/sd^2  (person offset u profiled with its cohort spread)
    out=np.full_like(g,np.inf)
    for u in shifts:
        x=g+dbar+u; Di=np.interp(x,g,D1,left=D1[0],right=D1[-1])+u**2/sd**2
        out=np.minimum(out,Di)
    return out-out.min()
rows=[]
for r,rr in zip(T.itertuples(), RR.itertuples()):
    R={}
    D1=D1s[r.hadm_id]; n1=rr.n_route1
    dbar,sd=offset(r.subject_id); R['off_mean']=dbar; R['off_sd']=sd
    D1c=correct(D1,dbar,sd) if n1>=3 else np.zeros_like(g)
    R['R1c_lo'],R['R1c_hi']=setfrom(D1c); R['R1c_pt']=np.exp(g[np.argmin(D1c)]) if n1>=3 else np.nan
    d,vd,sdd2=drift(r.subject_id)
    rng=np.random.default_rng(1000+int(r.hadm_id)%100000)
    rc=None
    o=out[(out.subject_id==r.subject_id)&(out.time<r.admit-pd.Timedelta(days=365))]
    if len(o):
        last=o.sort_values('time').iloc[-1]; Y=(r.admit-last.time).days/365.25; lo_=np.log(last.scr)
        rc=dict(r=lo_+d*Y, v=SE_OLD**2+sdd2*Y**2+vd*Y**2)
    if rc is not None:
        dr=(g-rc['r'])**2/rc['v']
        Ds=D1c+dr; R['STRICTc_lo'],R['STRICTc_hi']=setfrom(Ds); R['STRICTc_pt']=np.exp(g[np.argmin(Ds)])
        Q=Ds.min()-D1c.min() if n1>=3 else np.nan; R['Qc']=Q
        # validated pooling (Thm 8.4): pool only when Q passes, else Routes 2+3 alone
        if n1>=3 and Q<=chi2.ppf(.95,1): R['VAL_lo'],R['VAL_hi'],R['VAL_pt']=R['STRICTc_lo'],R['STRICTc_hi'],R['STRICTc_pt']
        else: R['VAL_lo'],R['VAL_hi'],R['VAL_pt']=rr.R23_real_lo,rr.R23_real_hi,rr.R23_real_pt
        kr,vk=route2(r.subject_id,r.age,r.female)
        lp=-.5*Ds-.5*(g-kr)**2/vk; w=np.exp(lp-lp.max()); w/=w.sum(); cdf=np.cumsum(w)
        R['PRIORc_lo'],R['PRIORc_hi'],R['PRIORc_pt']=np.exp(g[np.searchsorted(cdf,.025)]),np.exp(g[np.searchsorted(cdf,.975)]),np.exp((w*g).sum())
        R['I1c']=max(np.gradient(np.gradient(D1c,g),g)[np.argmin(D1c)]/2,0) if n1>=3 else 0.0; R['wrec_c']=(1/rc['v'])/(R['I1c']+1/rc['v'])
    rows.append(R)
RC=pd.DataFrame(rows); 
for col in RC.columns: RR[col]=RC[col].values
RR.to_csv('aki_routes_per_admission.csv',index=False)
print('offset (in-hospital asymptote vs outpatient), median of LOSO means', RR.off_mean.median().round(3),'spread', RR.off_sd.median().round(3))
extra=[('Route 1 corrected for in-hospital offset (Thm 8.6 shared nuisance)','R1c','strict'),('STRICT pooled, corrected Route 1 + 2 + 3','STRICTc','strict'),
       ('Validated pool: corrected pool if Q passes, else Routes 2+3 (Thm 8.4)','VAL','strict'),('PRIOR: corrected Route 1 + record + cohort prior','PRIORc','prior')]
res=[]
for name,k,tier in extra:
    lo=RR[k+'_lo'].values; hi=RR[k+'_hi'].values; m=~np.isnan(lo)
    calls=np.array([call(a,b,p) if mm else 'n/a' for a,b,p,mm in zip(lo,hi,peak,m)])
    pres=calls=='present'; absn=calls=='absent'; und=calls=='undetermined'; wrong=(pres&~ta)|(absn&ta)
    cov=(truth>=lo*(1-1e-9))&(truth<=hi*(1+1e-9)); pt=RR[k+'_pt'].values; pe=np.abs(np.log(pt/truth))
    ptdx=np.array([stage(b,p)>0 if b==b else False for b,p in zip(pt,peak)])
    res.append(dict(variant=name,tier=tier,n=int(m.sum()),present=int(pres.sum()),absent=int(absn.sum()),undetermined=int(und.sum()),wrong_calls=int(wrong.sum()),
        baseline_in_set_pct=round(100*cov[m].mean(),1),median_abs_log_error=round(np.nanmedian(pe[m]),3),point_dx_wrong=int(((ptdx!=ta)&m).sum())))
S2=pd.DataFrame(res); print(S2.to_string(index=False))
q=RR.Qc.dropna(); print('Q corrected: n',len(q),'reject',int((q>3.84).sum())); print('record info share corrected median', RR.wrec_c.median().round(3))
pd.concat([S,S2]).to_csv('aki_routes_summary.csv',index=False)

