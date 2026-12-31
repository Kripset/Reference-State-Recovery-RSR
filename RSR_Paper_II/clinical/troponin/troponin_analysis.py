#!/usr/bin/env python3
"""Troponin in chronic kidney disease: RSR routes alone and pooled (Paper II, Section 7, Tables 6, S7, S8, Figure 4).

Usage: python3 troponin_analysis.py MEDS_DIR OUT_DIR
MEDS_DIR is the MIMIC-IV Clinical Database Demo in MEDS form, version 0.0.1 (see data/get_mimic_demo_meds.py).
The simulation parts need no data. Runs top to bottom; intermediate files go to OUT_DIR/.cache.
"""
import os, sys, shutil
MEDS = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'meds')
OUT = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else os.path.abspath('out')
CACHE = os.path.join(OUT, '.cache'); MEDS_FLAT = os.path.join(CACHE, 'meds')
os.makedirs(MEDS_FLAT, exist_ok=True)
for sp in ['held_out', 'train', 'tuning']:   # the cells below read MEDS_FLAT/{split}.parquet
    dst = os.path.join(MEDS_FLAT, sp + '.parquet')
    if not os.path.exists(dst): shutil.copy(os.path.join(MEDS, 'data', sp, '0.parquet'), dst)
out = OUT
import matplotlib; matplotlib.use('Agg')

# %% ----
import pandas as pd, numpy as np
d=MEDS_FLAT; os.makedirs(d,exist_ok=True)
for sp in ['held_out','train','tuning']:
    fn=f'{d}/{sp}.parquet'
    if not os.path.exists(fn): urllib.request.urlretrieve(base+f'mimic-iv-demo-meds/0.0.1/data/{sp}/0.parquet',fn)
df=pd.concat([pd.read_parquet(f'{d}/{sp}.parquet') for sp in ['held_out','train','tuning']])
c=df.code.astype(str)
print(df.shape, df.subject_id.nunique())
print(c[c.str.contains('TROP|51002|51003|52642', case=False)].value_counts())
codes=pd.read_parquet(urllib.request.urlopen(base+'mimic-iv-demo-meds/0.0.1/metadata/codes.parquet')) if False else None


# %% ----
import numpy as np, pandas as pd, os
from scipy.optimize import brentq
out='troponin'; os.makedirs(out,exist_ok=True)
# Kinetics: Bateman curve; decay half-time 22 h (Baker 2015, hs-cTnT post-CABG), peak at 12 h (Baker 2015 STEMI 11.8 h)
ke=np.log(2)/22
ka=brentq(lambda k: np.log(k/ke)/(k-ke)-12, ke*1.01, 5)
tpk=np.log(ka/ke)/(ka-ke); gmax=np.exp(-ke*tpk)-np.exp(-ka*tpk)
def acute(tau,P): tau=np.asarray(tau,float); return np.where(tau>0, P*(np.exp(-ke*tau)-np.exp(-ka*tau))/gmax, 0.0)
print('ka',round(ka,4),'peak h',round(tpk,2))
URL=14.0
def esc01(c0,c1,tpres):
    d=abs(c1-c0)
    if (c0<5 and tpres>3) or (c0<12 and d<3): return 'rule-out'
    if c0>=52 or d>=5: return 'rule-in'
    return 'observe'
def esc02(c0,c2,tpres):
    d=abs(c2-c0)
    if (c0<5 and tpres>3) or (c0<14 and d<4): return 'rule-out'
    if c0>=52 or d>=10: return 'rule-in'
    return 'observe'
def rsr(ys,sig,z=1.96):
    ys=np.asarray(ys); lr=np.log(ys.max()/ys.min())
    if lr>z*sig*np.sqrt(2): return 'acute change identified'
    if ys.max()<URL: return 'no injury (below URL)'
    return 'not identified'
def rsr_rec(y0,brec,sig,sig_long,z=1.645):
    return 'acute rise identified' if np.log(y0/brec)>z*np.sqrt(sig**2+sig_long**2+sig**2) else ('no injury (below URL)' if y0<URL else 'not identified')
rng=np.random.default_rng(20261226)
Bs=[5,10,20,40,80,160]; taus=[1,2,3,6,12,24,48,72]; Ps=[0,50,300]
rows=[]; NREP=2000
for sig in [0.025,0.05]:
  for B in Bs:
    for P in Ps:
      for tau in taus:
        tt=np.array([tau,tau+1,tau+2]); c=B+acute(tt,P)
        e=rng.normal(0,sig,(NREP,3)); y=c*np.exp(e)
        brec=B*np.exp(rng.normal(0,0.126,NREP))  # stable record a month earlier, CVi monthly 12.6% (Fahim 2015)
        for r in range(NREP):
            rows.append((sig,B,P,tau,esc01(y[r,0],y[r,1],tau),esc02(y[r,0],y[r,2],tau),
                         rsr(y[r,:2],sig),rsr(y[r,[0,2]],sig),rsr_rec(y[r,0],brec[r],sig,0.126)))
S=pd.DataFrame(rows,columns=['sigma','B','P','tau','esc01','esc02','rsr01','rsr02','rsr_record'])
S.to_csv(CACHE+'/trop_sim_draws.csv.gz',index=False)
def tab(col):
    return (S.groupby(['sigma','P','B','tau'])[col].value_counts(normalize=True).unstack(fill_value=0))
summ=[]
for col in ['esc01','esc02','rsr01','rsr02','rsr_record']:
    t=tab(col).reset_index().melt(id_vars=['sigma','P','B','tau'],var_name='call',value_name='share'); t['rule']=col; summ.append(t)
summ=pd.concat(summ); summ=summ[summ.share>0]
summ.to_csv(OUT+f'/sim_calls_by_scenario.csv',index=False)
# headline: no-MI patients (P=0)
s0=S[(S.sigma==0.025)&(S.P==0)]
print('No acute injury, sigma 2.5%: share by baseline B')
print(pd.crosstab(s0.B,s0.esc01,normalize='index').round(3))
print(pd.crosstab(s0.B,s0.rsr01,normalize='index').round(3))
s0b=S[(S.sigma==0.05)&(S.P==0)]
print('sigma 5%'); print(pd.crosstab(s0b.B,s0b.esc01,normalize='index').round(3)); print(pd.crosstab(s0b.B,s0b.rsr01,normalize='index').round(3))


# %% ----
def share(df,col,val): return df.groupby(['B','tau'])[col].apply(lambda s:(s==val).mean()).unstack().round(2)
for P in [50,300]:
    s=S[(S.sigma==0.025)&(S.P==P)]
    print(f'\n=== acute P={P} ng/L, sigma 2.5% ===')
    print('ESC 0/1h rule-in'); print(share(s,'esc01','rule-in'))
    print('RSR 0/1h acute change identified'); print(share(s,'rsr01','acute change identified'))
    print('RSR 0/2h acute change identified'); print(share(s,'rsr02','acute change identified'))
    print('RSR with record, acute rise identified'); print(share(s,'rsr_record','acute rise identified'))
# record arm specificity in no-MI
s0=S[(S.sigma==0.025)&(S.P==0)]
print('no-MI, record arm calls'); print(pd.crosstab(s0.B,s0.rsr_record,normalize='index').round(3))
# noise-only false absolute delta >=5 (1h) and >=10 (2h) by B, analytic MC
fd=[]
for sig in [0.025,0.05]:
  for B in [10,20,30,40,52,80,160,300]:
    e=rng.normal(0,sig,(200000,3)); y=B*np.exp(e)
    fd.append(dict(sigma=sig,B=B,p_abs_d1h_ge5=(abs(y[:,1]-y[:,0])>=5).mean(),p_abs_d2h_ge10=(abs(y[:,2]-y[:,0])>=10).mean(),
                   p_abs_d1h_ge3=(abs(y[:,1]-y[:,0])>=3).mean(),p_rel_ge20=(abs(np.log(y[:,1]/y[:,0]))>=np.log(1.2)).mean()))
FD=pd.DataFrame(fd); FD.to_csv(OUT+f'/noise_false_delta.csv',index=False); print(FD.round(3))
# baseline precision from a decaying acute component: c(t)=B+D exp(-k t), log-normal noise sigma
def se_B(times,B,D,k,sig,k_known=True):
    t=np.asarray(times,float); c=B+D*np.exp(-k*t)
    J=np.column_stack([np.ones_like(t),np.exp(-k*t)] + ([] if k_known else [-D*t*np.exp(-k*t)]))/c[:,None]
    I=J.T@J/sig**2
    try: return float(np.sqrt(np.linalg.inv(I)[0,0]))
    except np.linalg.LinAlgError: return np.inf
pr=[]
for win in [1,2,3,6,12,24,48]:
    for kk in [True,False]:
        ts=[0,win] if kk else [0,win/2,win]
        pr.append(dict(window_h=win,k_known=kk,n_samples=len(ts),relSE_B=se_B(ts,40,100,ke,0.025,kk)/40))
PR=pd.DataFrame(pr); PR.to_csv(OUT+f'/baseline_precision_downslope.csv',index=False); print(PR.round(3))


# %% ----
import pandas as pd, numpy as np, os
d=MEDS_FLAT
df=pd.concat([pd.read_parquet(f'{d}/{sp}.parquet') for sp in ['held_out','train','tuning']]); c=df.code.astype(str)
t=df[c=='LAB//51003//ng/mL'][['subject_id','time','hadm_id','numeric_value','text_value']].copy()
print('text_value of NaN-numeric rows:', t[t.numeric_value.isna()].text_value.astype(str).value_counts().head(5).to_dict())
t['below_lod']=t.numeric_value.isna()
t['v']=t.numeric_value.fillna(0.005)  # <0.01 shown as half the LoD; flagged
adm=df[c.str.startswith('HOSPITAL_ADMISSION')][['subject_id','time','hadm_id']].rename(columns={'time':'admit'})
dis=df[c.str.startswith('HOSPITAL_DISCHARGE')][['subject_id','time','hadm_id']].rename(columns={'time':'disch'})
A=adm.merge(dis,on=['subject_id','hadm_id']).dropna(subset=['hadm_id'])
# assign troponins without hadm_id to an admission window if inside one (ED draws)
def assign(r):
    if pd.notna(r.hadm_id): return r.hadm_id
    a=A[(A.subject_id==r.subject_id)&(A.admit-pd.Timedelta(hours=24)<=r.time)&(r.time<=A.disch)]
    return a.hadm_id.iloc[0] if len(a) else np.nan
t['hadm']=t.apply(assign,axis=1)
print('rows',len(t),'unassigned',t.hadm.isna().sum(),'below LoD',int(t.below_lod.sum()))
dx=df[c.str.startswith('DIAGNOSIS')][['subject_id','hadm_id','code']].copy(); dc=dx.code.astype(str)
mi_h=set(dx[dc.str.match(r'DIAGNOSIS//ICD//(9//410|10//I21|10//I22)')].hadm_id)
ckd_s=set(dx[dc.str.match(r'DIAGNOSIS//ICD//(9//585|10//N18|9//403|9//404|10//I12|10//I13)')].subject_id)
esrd_s=set(dx[dc.str.match(r'DIAGNOSIS//ICD//(9//5856|10//N186|9//V451|10//Z992)')].subject_id)
sig=0.10; RCV=np.exp(1.96*np.sqrt(2)*sig)-1  # 10% CV at 0.03 ng/mL (FDA K051752); analytic only
rows=[]
for h,g in t.dropna(subset=['hadm']).groupby('hadm'):
    g=g.sort_values('time'); s=g.subject_id.iloc[0]
    prior=t[(t.subject_id==s)&(t.time<g.time.iloc[0]-pd.Timedelta(days=30))]
    v=g.v.values; vmax,vmin=v.max(),v.min()
    nd=len(g)
    if nd<2: call='single value: change not observable'
    else:
        ch=(vmax/vmin-1>RCV) and (vmax-vmin>=0.02)
        if ch: call='acute change identified'
        elif g.below_lod.all() or vmax<=0.01: call='no injury (at or below LoD/URL)'
        else: call='not identified (elevated, flat)'
    rows.append(dict(hadm=h,subject=s,n=nd,first=v[0],max=vmax,min=vmin,hours=(g.time.iloc[-1]-g.time.iloc[0]).total_seconds()/3600,
        any_below_lod=bool(g.below_lod.any()),mi_code=h in mi_h,ckd=s in ckd_s,esrd=s in esrd_s,n_prior_trop=len(prior),
        baseline_upper_bound=vmin if nd>=2 else v[0], call=call))
R=pd.DataFrame(rows); R.to_csv(OUT+'/mimic_demo_per_admission.csv',index=False)
print('admissions',len(R),'subjects',R.subject.nunique(),'| >=2 values',(R.n>=2).sum(),'| CKD adm',R.ckd.sum(),'| ESRD adm',R.esrd.sum(),'| MI-coded adm',R.mi_code.sum())
print('RCV used', round(RCV,3))
tab=pd.crosstab(R.call,[R.ckd],margins=True); print(tab)
print(pd.crosstab(R.call,R.mi_code,margins=True))
print('CKD admissions with prior troponin >30 d earlier:', int(((R.ckd)&(R.n_prior_trop>0)).sum()))
print(R[R.ckd&(R.n>=2)][['n','hours','first','min','max','mi_code','esrd','call']].sort_values('max').to_string())


# %% ----
from scipy.stats import fisher_exact
el=R[(R.n>=2)&R.call.isin(['acute change identified','not identified (elevated, flat)'])]
ct=pd.crosstab(el.ckd,el.call); print(ct); print('Fisher', fisher_exact(ct.values))
sl=np.sqrt(0.10**2+0.10**2+0.126**2)  # two analytic draws + monthly CVi (Fahim 2015)
thr=np.exp(1.645*sl)-1; print('record one-sided threshold +%.0f%%'%(100*thr))
out_rows=[]
for _,r in R[(R.ckd)&(R.call=='not identified (elevated, flat)')].iterrows():
    g0=t[(t.hadm==r.hadm)].time.min()
    pr=t[(t.subject_id==r.subject)&(t.time<g0-pd.Timedelta(days=30))&(~t.below_lod)]
    prb=t[(t.subject_id==r.subject)&(t.time<g0-pd.Timedelta(days=30))]
    if len(prb)==0: verdict='no prior record'; rec=np.nan
    else:
        rec=prb.v.min()  # lowest earlier value: an upper bound on chronic level at that time
        verdict='rise over record identified' if (r['min']/rec-1>thr and r['min']-rec>=0.02) else 'consistent with chronic level'
    out_rows.append(dict(hadm=r.hadm,min_now=r['min'],max_now=r['max'],lowest_prior=rec,n_prior=len(prb),verdict=verdict,mi_code=r.mi_code))
P3=pd.DataFrame(out_rows); P3.to_csv(OUT+'/mimic_demo_flat_ckd_vs_prior_record.csv',index=False); print(P3.to_string()); print(P3.verdict.value_counts())


# %% ----
import os
# plotting helpers from the original analysis environment are replaced by no-ops; figures use matplotlib defaults
apply_figure_style = set_frame = panel_letter = goodness_arrow = check_figure = render_check = panel_crops = lambda *a, **k: {}
import matplotlib.pyplot as plt, numpy as np, pandas as pd
apply_figure_style(sizes=(9,8,7))
s0=S[(S.sigma==0.025)&(S.P==0)]
esc=pd.crosstab(s0.B,s0.esc01,normalize='index'); rs=pd.crosstab(s0.B,s0.rsr01,normalize='index')
print(esc.round(3)); print(rs.round(3))
fig,axs=plt.subplots(1,3,figsize=(7.2,2.7),layout='constrained')
ax=axs[0]; Bs_=list(esc.index); x=np.arange(len(Bs_)); w=0.38
cols={'rule-out':'#9AA5B1','observe':'#E0B04A','rule-in':'#C0392B'}
bot=np.zeros(len(x))
for k in ['rule-out','observe','rule-in']:
    v=esc.get(k,pd.Series(0,index=esc.index)).values; ax.bar(x-w/2-0.01,v,w,bottom=bot,color=cols[k],label='ESC '+k); bot+=v
cols2={'no injury (below URL)':'#9AA5B1','not identified':'#FFFFFF','acute change identified':'#1F5A99'}
bot=np.zeros(len(x))
for k,lab in [('no injury (below URL)','RSR below URL'),('not identified','RSR not identified'),('acute change identified','RSR acute (noise)')]:
    v=rs.get(k,pd.Series(0,index=rs.index)).values; ax.bar(x+w/2+0.01,v,w,bottom=bot,color=cols2[k],edgecolor='#1F5A99',hatch='///' if k=='no injury (below URL)' else None,linewidth=0.6,label=lab); bot+=v
ax.set_xticks(x,[str(b) for b in Bs_]); ax.set_xlabel('Chronic baseline (ng/L)'); ax.set_ylabel('Share of patients')
ax.set_title('No acute injury: ESC (left) vs RSR (right)',loc='left'); ax.set_ylim(0,1.02)
ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.3),ncols=2,fontsize=7,handlelength=1)
ax=axs[1]
for B,ls in [(40,'-'),(160,'--')]:
    s=S[(S.sigma==0.025)&(S.P==50)&(S.B==B)]
    for col,val,cc,mk in [('rsr01','acute change identified','#7FA7D6','o'),('rsr02','acute change identified','#1F5A99','s'),('rsr_record','acute rise identified','#2E8B57','^')]:
        y=s.groupby('tau')[col].apply(lambda z:(z==val).mean())
        ax.plot(y.index,y.values,ls=ls,marker=mk,ms=3,color=cc,lw=1)
ax.set_xscale('log'); ax.set_xticks([1,3,6,12,24,72],['1','3','6','12','24','72'])
ax.set_xlabel('Hours from onset to first draw'); ax.set_ylabel('Share with acute injury identified'); ax.set_ylim(-0.02,1.05)
ax.set_title('Small MI (peak +50 ng/L)',loc='left')
from matplotlib.lines import Line2D
h=[Line2D([],[],color='#7FA7D6',marker='o',ms=3,lw=1,label='RSR 0/1h'),Line2D([],[],color='#1F5A99',marker='s',ms=3,lw=1,label='RSR 0/2h'),
   Line2D([],[],color='#2E8B57',marker='^',ms=3,lw=1,label='RSR + old record'),Line2D([],[],color='k',ls='-',lw=1,label='baseline 40'),Line2D([],[],color='k',ls='--',lw=1,label='baseline 160')]
ax.legend(handles=h,loc='upper center',bbox_to_anchor=(0.5,-0.3),ncols=2,fontsize=7,handlelength=1.6)
ax=axs[2]
for kk,cc,mk,lab in [(True,'#1F5A99','o','decay rate known, 2 draws'),(False,'#C77C02','s','decay rate unknown, 3 draws')]:
    q=PR[PR.k_known==kk]; ax.plot(q.window_h,q.relSE_B,marker=mk,ms=3,color=cc,lw=1,label=lab)
ax.axhline(0.1,color='#6B6B6B',lw=0.7,ls=':'); ax.text(1.05,0.12,'10% precision',fontsize=7,color='#6B6B6B')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xticks([1,3,6,12,24,48],['1','3','6','12','24','48'])
ax.set_yticks([0.01,0.1,1,10,100,1000],['1%','10%','100%','10×','100×','1000×'])
ax.set_xlabel('Sampling window (h)'); ax.set_ylabel('Relative SE of chronic baseline')
ax.set_title('Baseline from the downslope',loc='left')
ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.3),ncols=1,fontsize=7)
for a,l in zip(axs,'abc'): panel_letter(a,l)
# Shows: Troponin in CKD, simulation: a stacked bars of ESC 0/1h and RSR calls by chronic baseline with no acute injury (ESC rule-in 100% at 80 and 160 ng/L); b share of small MIs identified by RSR vs presentation time; c baseline SE vs window.
# Methods:
# 1. Simulated hs-cTnT = chronic baseline + Bateman acute curve (decay half-time 22 h, peak 12 h after onset), log-normal noise SD 2.5%; 2,000 draws per scenario, seed 20261226.
# 2. ESC 0/1h calls use the 2023 ESC hs-cTnT cut-offs (<5, <12 with delta <3, >=52 or delta >=5 ng/L).
# 3. RSR calls: acute change identified when the log ratio of draws exceeds 1.96*sqrt(2)*SD; not identified when flat and above 14 ng/L.
# 4. 'Old record' = a stable value a month earlier with within-person CV 12.6% (Fahim 2015), one-sided 95% threshold.
# 5. Panel c: Fisher-information SE of the baseline for baseline 40, acute 100 ng/L decaying at 22 h half-time, SD 2.5%.
fig.savefig(OUT+'/troponin_rsr_simulation.png')
check_figure(fig,OUT+'/troponin_rsr_simulation.png',final_width_in=7.2,min_pt=7)
plt.close(fig)


# %% ----
import matplotlib.pyplot as plt
pass
apply_figure_style(sizes=(9,8,7))
fig,axs=plt.subplots(1,3,figsize=(7.0,2.7),layout='constrained')
ax=axs[0]; Bs_=list(esc.index); x=np.arange(len(Bs_)); w=0.38
bot=np.zeros(len(x))
for k in ['rule-out','observe','rule-in']:
    v=esc.get(k,pd.Series(0,index=esc.index)).values; ax.bar(x-w/2-0.01,v,w,bottom=bot,color=cols[k],label='ESC '+k); bot+=v
bot=np.zeros(len(x))
for k,lab in [('no injury (below URL)','RSR below URL'),('not identified','RSR not identified'),('acute change identified','RSR acute (noise)')]:
    v=rs.get(k,pd.Series(0,index=rs.index)).values; ax.bar(x+w/2+0.01,v,w,bottom=bot,color=cols2[k],edgecolor='#1F5A99',hatch='///' if k=='no injury (below URL)' else None,linewidth=0.6,label=lab); bot+=v
ax.set_xticks(x,[str(b) for b in Bs_]); ax.set_xlabel('Chronic baseline (ng/L)'); ax.set_ylabel('Share of patients')
ax.set_title('No acute injury',loc='left'); ax.set_ylim(0,1.02)
ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.3),ncols=2,fontsize=7,handlelength=1)
ax=axs[1]
for B,ls in [(40,'-'),(160,'--')]:
    s=S[(S.sigma==0.025)&(S.P==50)&(S.B==B)]
    for col,val,cc,mk in [('rsr01','acute change identified','#7FA7D6','o'),('rsr02','acute change identified','#1F5A99','s'),('rsr_record','acute rise identified','#2E8B57','^')]:
        y=s.groupby('tau')[col].apply(lambda z:(z==val).mean())
        ax.plot(y.index,y.values,ls=ls,marker=mk,ms=3,color=cc,lw=1)
ax.set_xscale('log'); ax.set_xticks([1,3,6,12,24,72],['1','3','6','12','24','72'])
ax.set_xlabel('Hours from onset to first draw'); ax.set_ylabel('Share identified as acute'); ax.set_ylim(-0.02,1.05)
ax.set_title('Small MI (+50 ng/L peak)',loc='left')
ax.legend(handles=h,loc='upper center',bbox_to_anchor=(0.5,-0.3),ncols=2,fontsize=7,handlelength=1.6)
ax=axs[2]
for kk,cc,mk,lab in [(True,'#1F5A99','o','decay rate known, 2 draws'),(False,'#C77C02','s','decay rate unknown, 3 draws')]:
    q=PR[PR.k_known==kk]; ax.plot(q.window_h,q.relSE_B,marker=mk,ms=3,color=cc,lw=1,label=lab)
ax.axhline(0.1,color='#6B6B6B',lw=0.7,ls=':'); ax.text(1.05,0.12,'10% precision',fontsize=7,color='#6B6B6B')
ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xticks([1,3,6,12,24,48],['1','3','6','12','24','48'])
ax.set_yticks([0.01,0.1,1,10,100,1000],['1%','10%','100%','10×','100×','1000×'])
ax.set_xlabel('Sampling window (h)'); ax.set_ylabel('Relative SE of baseline')
ax.set_title('Baseline from downslope',loc='left')
ax.legend(loc='upper center',bbox_to_anchor=(0.5,-0.3),ncols=1,fontsize=7)
for a,l in zip(axs,'abc'): panel_letter(a,l)
# Shows: Troponin in CKD, simulation: a ESC 0/1h vs RSR calls by chronic baseline with no acute injury (ESC rule-in 100% at 80 and 160 ng/L, RSR not identified 95%); b small MIs identified by RSR vs presentation time; c baseline SE vs window.
# Changed: shorter titles and axis labels so nothing overlaps.
# Methods:
# 1. Simulated hs-cTnT = chronic baseline + Bateman acute curve (decay half-time 22 h, peak 12 h after onset), log-normal noise SD 2.5%; 2,000 draws per scenario, seed 20261226.
# 2. ESC 0/1h calls use the 2023 ESC hs-cTnT cut-offs (<5, <12 with delta <3, >=52 or delta >=5 ng/L).
# 3. RSR calls: acute change identified when the log ratio of draws exceeds 1.96*sqrt(2)*SD; not identified when flat and above 14 ng/L.
# 4. 'Old record' = a stable value a month earlier with within-person CV 12.6% (Fahim 2015), one-sided 95% threshold.
# 5. Panel c: Fisher-information SE of the baseline for baseline 40, acute 100 ng/L decaying at 22 h half-time, SD 2.5%.
fig.savefig(OUT+'/troponin_rsr_simulation.png')
check_figure(fig,OUT+'/troponin_rsr_simulation.png',final_width_in=7.2,min_pt=7)
plt.close(fig)


# %% ----
import numpy as np, pandas as pd, os, time
from scipy.optimize import brentq
from scipy.stats import norm, chi2
os.makedirs(OUT+'/pooled',exist_ok=True)
ke=np.log(2)/22; ka=brentq(lambda k: np.log(k/ke)/(k-ke)-12, ke*1.01, 5)
tpk=np.log(ka/ke)/(ka-ke); gmax=np.exp(-ke*tpk)-np.exp(-ka*tpk)
def g(t,ke_=ke,ka_=ka):
    t=np.asarray(t,float); gm=np.exp(-ke_*np.log(ka_/ke_)/(ka_-ke_))-np.exp(-ka_*np.log(ka_/ke_)/(ka_-ke_))
    return np.where(t>0,(np.exp(-ke_*t)-np.exp(-ka_*t))/gm,0.0)
URL=14.0; SIG=0.025; SIG_REC=np.sqrt(0.126**2+SIG**2)   # record: monthly within-person CV 12.6% (Fahim 2015) + analytic
MU_POP=np.log(30.0); TAU_POP=0.69   # cohort prior: my pick of median 30 ng/L; log-SD 0.69 from between-person CV ~80% (Fahim 2015, Corte 2015)
TAUG=np.exp(np.linspace(np.log(0.25),np.log(96),28)); PREL=np.r_[0,np.exp(np.linspace(np.log(0.02),np.log(60),39))]
BREL=np.exp(np.linspace(np.log(0.03),np.log(1.4),40))
def profile(y,t,sig,rec=None,sig_r=None,prior=None):
    """Grid profile likelihood. Returns stat (H0 no acute vs H1), B set ratio, B set lower-edge flag, Bhat."""
    ly=np.log(y); m=y.min()
    B=m*BREL; P=m*PREL
    G=g(TAUG[:,None]+t[None,:])                         # tau x n
    C=B[:,None,None,None]+P[None,None,:,None]*G[None,:,None,:]   # B x tau x P x n
    R=(((ly-np.log(C))/sig)**2).sum(-1)
    pen=np.zeros(len(B))
    if rec is not None: pen+=((np.log(rec)-np.log(B))/sig_r)**2
    if prior is not None: pen+=((np.log(B)-prior[0])/prior[1])**2
    R=R+pen[:,None,None]
    prof=R.min((1,2)); r1=prof.min(); r0=R[:,:,0].min()
    inset=prof-r1<=3.84; idx=np.where(inset)[0]
    lo_edge=idx[0]==0
    return dict(stat=r0-r1, ratio=B[idx[-1]]/B[idx[0]], lo_edge=lo_edge, Bhat=B[prof.argmin()])
VARIANTS={ # name: (draw indices, use record, use prior, tier)
 'R1 0/1h':([0,1],False,False,'data'), 'R1 0/2h':([0,2],False,False,'data'),
 'R3 one draw + record':([0],True,False,'data'),
 'R1+R3 0/1h':([0,1],True,False,'data'), 'R1+R3 0/2h':([0,2],True,False,'data'),
 'R2 one draw + cohort':([0],False,True,'prior'), 'R2+R1 0/2h':([0,2],False,True,'prior'),
 'R2+R1+R3 0/2h':([0,2],True,True,'prior')}
def simulate(rng,n,prev):
    B=np.exp(rng.normal(MU_POP,TAU_POP,n)); acute=rng.random(n)<prev
    P=np.where(acute,np.exp(rng.normal(np.log(100),1.0,n)),0.0)   # my pick: peak acute rise median 100 ng/L
    tau=np.exp(rng.uniform(np.log(1),np.log(48),n))               # my pick: 1-48 h onset to first draw
    t=np.array([0.,1.,2.]); c=B[:,None]+P[:,None]*g(tau[:,None]+t[None,:])
    y=c*np.exp(rng.normal(0,SIG,(n,3))); rec=B*np.exp(rng.normal(0,SIG_REC,n))
    return dict(B=B,acute=acute,P=P,tau=tau,y=y,rec=rec)
def run_variants(D):
    out={k:[] for k in VARIANTS}; t=np.array([0.,1.,2.])
    for i in range(len(D['B'])):
        for k,(ix,ur,up,_) in VARIANTS.items():
            out[k].append(profile(D['y'][i,ix],t[ix],SIG,D['rec'][i] if ur else None,SIG_REC,(MU_POP,TAU_POP) if up else None))
    return {k:pd.DataFrame(v) for k,v in out.items()}
rng=np.random.default_rng(20261227)
t0=time.time()
NULL=simulate(rng,3000,0.0); Rn=run_variants(NULL)
crit={k:np.quantile(v.stat,0.95) for k,v in Rn.items()}
print('null calibration s',round(time.time()-t0,1)); print({k:round(c,2) for k,c in crit.items()})
TEST=simulate(rng,4000,0.30); Rt=run_variants(TEST)
print('test s',round(time.time()-t0,1))
import pickle; pickle.dump(dict(NULL=NULL,TEST=TEST,Rn=Rn,Rt=Rt,crit=crit),open(CACHE+'/trop_pooled.pkl','wb'))


# %% ----
def esc01(c0,c1,tp):
    d=abs(c1-c0)
    if (c0<5 and tp>3) or (c0<12 and d<3): return 'neg'
    if c0>=52 or d>=5: return 'pos'
    return 'ind'
def esc02(c0,c2,tp):
    d=abs(c2-c0)
    if (c0<5 and tp>3) or (c0<14 and d<4): return 'neg'
    if c0>=52 or d>=10: return 'pos'
    return 'ind'
RATIO_ID=1.5  # my pick: baseline counted identified when its 95% set spans less than a factor 1.5
def call(r,crit_k,ymax):
    if r.stat>crit_k: return 'pos'
    if ymax<URL: return 'neg'
    if (not r.lo_edge) and r.ratio<RATIO_ID: return 'neg'
    return 'ind'
Y=TEST['y']; tp=TEST['tau']; ac=TEST['acute']
calls={'ESC 0/1h':np.array([esc01(Y[i,0],Y[i,1],tp[i]) for i in range(len(tp))]),
       'ESC 0/2h':np.array([esc02(Y[i,0],Y[i,2],tp[i]) for i in range(len(tp))])}
for k,(ix,ur,up,tier) in VARIANTS.items():
    ym=Y[:,ix].max(1); calls[k]=np.array([call(r,crit[k],ym[i]) for i,r in enumerate(Rt[k].itertuples())])
rows=[]
for k,cv in calls.items():
    tier='current rule' if k.startswith('ESC') else VARIANTS[k][3]
    a=cv[ac]; n=cv[~ac]
    dec_a=(a!='ind').sum(); dec_n=(n!='ind').sum()
    rows.append(dict(rule=k,tier=tier,
        acute_called_pos=(a=='pos').mean(), acute_called_neg=(a=='neg').mean(), acute_ind=(a=='ind').mean(),
        noacute_called_pos=(n=='pos').mean(), noacute_called_neg=(n=='neg').mean(), noacute_ind=(n=='ind').mean(),
        sens_decided=(a=='pos').sum()/max(dec_a,1), spec_decided=(n=='neg').sum()/max(dec_n,1)))
M=pd.DataFrame(rows); M.to_csv(OUT+'/sim_route_scores.csv',index=False)
pd.set_option('display.width',200); print(M.round(3).to_string(index=False))
# by baseline band (CKD-high baseline >=52 vs lower) for key rules
band=np.where(TEST['B']>=52,'B>=52','B<52')
rows=[]
for k in ['ESC 0/1h','ESC 0/2h','R1 0/2h','R3 one draw + record','R1+R3 0/2h','R2 one draw + cohort','R2+R1+R3 0/2h']:
    for b in ['B<52','B>=52']:
        m=band==b; cv=calls[k]
        rows.append(dict(rule=k,band=b,n_acute=int((ac&m).sum()),n_noacute=int((~ac&m).sum()),
            acute_pos=(cv[ac&m]=='pos').mean(),acute_ind=(cv[ac&m]=='ind').mean(),noacute_pos=(cv[~ac&m]=='pos').mean(),noacute_ind=(cv[~ac&m]=='ind').mean()))
MB=pd.DataFrame(rows); MB.to_csv(OUT+'/sim_route_scores_by_baseline.csv',index=False); print(MB.round(3).to_string(index=False))
pickle.dump(calls,open(CACHE+'/trop_calls.pkl','wb'))


# %% ----
def eff(J,W):
    I=J.T@W@J
    s=np.sqrt(np.maximum(np.diag(I),1e-300)); s[s<1e-140]=1.0; I=I/np.outer(s,s)
    if I.shape[0]==1: return I[0,0]*s[0]**2
    e=I[0,0]-I[0,1:]@np.linalg.pinv(I[1:,1:],rcond=1e-13,hermitian=True)@I[1:,0]
    return max(e,0)*s[0]**2 if e>1e-11 else 0.0
def dg(t,h=1e-4): return (g(t+h)-g(t-h))/(2*h)
def J_r1(B,P,tau,t):
    c=B+P*g(tau+t); return np.column_stack([B/c, P*g(tau+t)/c, P*dg(tau+t)/c])   # psi=logB, logP, tau
def info_table(B,P,tau,t):
    J1=J_r1(B,P,tau,t); W1=np.eye(len(t))/SIG**2
    J3=np.array([[1.,0,0]]); W3=np.array([[1/SIG_REC**2]])
    J2=np.array([[1.,0,0]]); W2=np.array([[1/TAU_POP**2]])
    out={}
    # target psi (baseline): column 0
    out['I_psi R1']=eff(J1,W1); out['I_psi R3']=eff(J3,W3); out['I_psi R1+R3 pooled']=eff(np.vstack([J1,J3]),np.diag(np.r_[np.diag(W1),np.diag(W3)]))
    out['I_psi R2 prior']=eff(J2,W2); out['I_psi R1+R2+R3']=eff(np.vstack([J1,J3,J2]),np.diag(np.r_[np.diag(W1),np.diag(W3),np.diag(W2)]))
    # target: log acute amount at first draw, h = log(P g(tau)); reparametrise columns so h is column 0
    a=P*g(tau); dh_dlogP=1.0; dh_dtau=dg(tau)/g(tau) if g(tau)>0 else 0
    # theta' = (h, psi, tau) with logP = h - log g(tau)  => d/dh = d/dlogP ; d/dtau|h = d/dtau - (g'/g) d/dlogP
    def rep(J): return np.column_stack([J[:,1], J[:,0], J[:,2]-dh_dtau*J[:,1]])
    out['I_acute R1']=eff(rep(J1),W1); out['I_acute R1+R3 pooled']=eff(rep(np.vstack([J1,J3])),np.diag(np.r_[np.diag(W1),np.diag(W3)]))
    return out
rows=[]
for lab,tau in [('upslope, 2 h after onset',2),('near peak, 12 h',12),('downslope, 30 h',30)]:
    for tl,t in [('0/2h',np.array([0.,2.])),('0/1/2h',np.array([0.,1.,2.])),('0/6/24h',np.array([0.,6.,24.]))]:
        r=info_table(40.,50.,tau,t); r.update(phase=lab,draws=tl); rows.append(r)
IT=pd.DataFrame(rows)[['phase','draws','I_psi R1','I_psi R3','I_psi R1+R3 pooled','I_psi R2 prior','I_psi R1+R2+R3','I_acute R1','I_acute R1+R3 pooled']]
IT['pooled_ge_sum']=IT['I_psi R1+R3 pooled']>=IT['I_psi R1']+IT['I_psi R3']-1e-9
IT['se_psi R1+R3 (%)']=100/np.sqrt(IT['I_psi R1+R3 pooled'])
IT.to_csv(OUT+'/efficient_information.csv',index=False)
print(IT.round(3).to_string(index=False))


# %% ----
BF=np.exp(np.linspace(np.log(0.02),np.log(1.3),160))
def prof_psi(y,t,sig,ke_):
    ka_=brentq(lambda k: np.log(k/ke_)/(k-ke_)-12, ke_*1.01, 5)
    ly=np.log(y); m=y.min(); B=m*BF; P=m*PREL
    G=g(TAUG[:,None]+t[None,:],ke_,ka_)
    C=B[:,None,None,None]+P[None,None,:,None]*G[None,:,None,:]
    prof=(((ly-np.log(C))/sig)**2).sum(-1).min((1,2))
    i=prof.argmin(); lb=np.log(B); inset=prof-prof[i]<=1.0
    se=(lb[inset].max()-lb[inset].min())/2
    edge = inset[0]
    return lb[i], max(se,1e-3), edge
TX=np.array([0.,3.,6.,12.,24.])
def qsim(rng,n,fault=None,hl_true=22.0):
    res=[]
    for _ in range(n):
        B=np.exp(rng.normal(MU_POP,TAU_POP)); P=np.exp(rng.normal(np.log(150),0.6)); tau=rng.uniform(12,36)
        hl=hl_true if np.isscalar(hl_true) else rng.uniform(*hl_true)
        ke_=np.log(2)/hl; ka_=brentq(lambda k: np.log(k/ke_)/(k-ke_)-12, ke_*1.01, 5)
        c=B+P*g(tau+TX,ke_,ka_); y=c*np.exp(rng.normal(0,SIG,len(TX)))
        brec=B*np.exp(rng.normal(0,SIG_REC))
        if fault=='record drift': brec/=1.5          # chronic level 50% higher now than at the record
        if fault=='assay recalibration ×1.25': y=y*1.25; brec*=1.25
        p1,se1,edge=prof_psi(y,TX,SIG,ke)
        p3,se3=np.log(brec),SIG_REC
        Q=(p1-p3)**2/(se1**2+se3**2)
        w1,w3=1/se1**2,1/se3**2; pp=(w1*p1+w3*p3)/(w1+w3)
        res.append(dict(psi=np.log(B),p1=p1,se1=se1,edge=edge,p3=p3,Q=Q,pooled=pp,se_pooled=(w1+w3)**-0.5,hl=hl))
    return pd.DataFrame(res)
rng=np.random.default_rng(7)
QR=[]
for f,hl in [(None,22.0),('record drift',22.0),('kinetics wrong (true half-life 30 h)',30.0),('assay recalibration ×1.25',22.0)]:
    d=qsim(rng,600,f if f in ('record drift','assay recalibration ×1.25') else None,hl)
    QR.append(dict(fault=f or 'none',n=len(d),route1_identified=(~d.edge).mean(),median_se_route1=d.se1.median(),
        Q_reject_5pct=(d.Q>chi2.ppf(0.95,1)).mean(),pooled_bias=(d.pooled-d.psi).mean(),
        pooled_cover95=(abs(d.pooled-d.psi)<=1.96*d.se_pooled).mean()))
QR=pd.DataFrame(QR); QR.to_csv(OUT+'/concurrent_validation_Q.csv',index=False); print(QR.round(3).to_string(index=False))
# First version of the Cor 8.10 check; superseded by the final cell below, which writes route1_bias_aware_interval.csv.
try:
    # Cor 8.10: Route 1 alone, half-life uncertain 17-27 h (Baker 2015: 22 +/- 5 h)
    def c_alpha(b,alpha=0.05):
        return brentq(lambda c: norm.cdf(c-b)-norm.cdf(-c-b)-(1-alpha), 0, 50)
    rows=[]
    for _ in range(500):
        B=np.exp(rng.normal(MU_POP,TAU_POP)); P=np.exp(rng.normal(np.log(150),0.6)); tau=rng.uniform(12,36); hl=rng.uniform(17,27)
        ke_=np.log(2)/hl; ka_=brentq(lambda k: np.log(k/ke_)/(k-ke_)-12, ke_*1.01, 5)
        y=(B+P*g(tau+TX,ke_,ka_))*np.exp(rng.normal(0,SIG,len(TX)))
        p,se,edge=prof_psi(y,TX,SIG,ke)
        pa=prof_psi(y,TX,SIG,np.log(2)/17)[0]; pb=prof_psi(y,TX,SIG,np.log(2)/27)[0]
        b=max(abs(pa-p),abs(pb-p)); c=c_alpha(b/se)
        rows.append(dict(err=p-np.log(B),se=se,bias_bound=b,c=c,naive=abs(p-np.log(B))<=1.96*se,aware=abs(p-np.log(B))<=c*se,edge=edge))
    CB=pd.DataFrame(rows); CB.to_csv(CACHE+'/cor810_draws.csv',index=False)
    S810=dict(n=len(CB),route1_identified=(~CB.edge).mean(),median_se=CB.se.median(),median_bias_bound=CB.bias_bound.median(),median_c=CB.c.median(),
              naive_cover=CB.naive.mean(),aware_cover=CB.aware.mean(),median_aware_halfwidth=(CB.c*CB.se).median())
    pd.DataFrame([S810]).to_csv(OUT+'/route1_bias_aware_interval.csv',index=False); print({k:round(float(v),3) for k,v in S810.items()})
    
except ValueError as e:
    print('first Cor 8.10 pass stopped:', e)

# %% ----
d=MEDS_FLAT
df=pd.concat([pd.read_parquet(f'{d}/{sp}.parquet') for sp in ['held_out','train','tuning']]); c=df.code.astype(str)
t=df[c=='LAB//51003//ng/mL'][['subject_id','time','hadm_id','numeric_value']].copy()
t['below_lod']=t.numeric_value.isna(); t['v']=t.numeric_value.fillna(0.005)*1000   # ng/L; <10 set to 5
adm=df[c.str.startswith('HOSPITAL_ADMISSION')][['subject_id','time','hadm_id']].rename(columns={'time':'admit'})
dis=df[c.str.startswith('HOSPITAL_DISCHARGE')][['subject_id','time','hadm_id']].rename(columns={'time':'disch'})
A=adm.merge(dis,on=['subject_id','hadm_id']).dropna(subset=['hadm_id'])
def assign(r):
    if pd.notna(r.hadm_id): return r.hadm_id
    a=A[(A.subject_id==r.subject_id)&(A.admit-pd.Timedelta(hours=24)<=r.time)&(r.time<=A.disch)]
    return a.hadm_id.iloc[0] if len(a) else np.nan
t['hadm']=t.apply(assign,axis=1)
dx=df[c.str.startswith('DIAGNOSIS')][['subject_id','hadm_id','code']]; dc=dx.code.astype(str)
mi_h=set(dx[dc.str.match(r'DIAGNOSIS//ICD//(9//410|10//I21|10//I22)')].hadm_id)
ckd_s=set(dx[dc.str.match(r'DIAGNOSIS//ICD//(9//585|10//N18|9//403|9//404|10//I12|10//I13)')].subject_id)
SD=0.10; SDR=np.sqrt(0.126**2+SD**2); URLc=10.0
adms=[]
for h,gq in t.dropna(subset=['hadm']).groupby('hadm'):
    gq=gq.sort_values('time'); tt=(gq.time-gq.time.iloc[0]).dt.total_seconds().values/3600
    k=tt<=48; s=gq.subject_id.iloc[0]
    prior=t[(t.subject_id==s)&(t.time<gq.time.iloc[0]-pd.Timedelta(days=30))]
    adms.append(dict(hadm=h,subject=s,y=gq.v.values[k],t=tt[k],rec=np.median(prior.v) if len(prior) else np.nan,
                     ckd=s in ckd_s,mi=h in mi_h))
# Route 2 cohort: leave-one-out, CKD patients' lowest in-admission value (log), one per subject
low=pd.DataFrame([dict(subject=a['subject'],ckd=a['ckd'],lo=np.log(a['y'].min())) for a in adms]).groupby('subject').agg(lo=('lo','min'),ckd=('ckd','first'))
def cohort_prior(subj,ckd):
    q=low[(low.ckd==ckd)&(low.index!=subj)].lo; return (q.mean(), max(q.std(),0.3))
DV={'R1 serial':(True,False,False),'R3 first draw + record':(False,True,False),'R1+R3':(True,True,False),
    'R2 first draw + cohort':(False,False,True),'R2+R1':(True,False,True),'R2+R1+R3':(True,True,True)}
rng=np.random.default_rng(11); rows=[]
for a in adms:
    for vn,(u1,u3,u2) in DV.items():
        if u3 and np.isnan(a['rec']): continue
        if u1 and len(a['y'])<2: continue
        y=a['y'] if u1 else a['y'][:1]; tt=a['t'] if u1 else a['t'][:1]
        pr=cohort_prior(a['subject'],a['ckd']) if u2 else None
        r=profile(y,tt,SD,a['rec'] if u3 else None,SDR,pr)
        # parametric null: no acute component, baseline at the fitted H0 level
        b0=np.exp(np.mean(np.log(y))) if not u3 else np.exp((np.sum(np.log(y))/SD**2+np.log(a['rec'])/SDR**2)/(len(y)/SD**2+1/SDR**2))
        ns=[]
        for _ in range(150):
            ys=b0*np.exp(rng.normal(0,SD,len(y))); rs=b0*np.exp(rng.normal(0,SDR)) if u3 else None
            ns.append(profile(ys,tt,SD,rs,SDR,pr)['stat'])
        cr=np.quantile(ns,0.95)
        if r['stat']>cr: cl='acute identified'
        elif y.max()<URLc: cl='no injury (below URL)'
        elif (not r['lo_edge']) and r['ratio']<RATIO_ID: cl='chronic only (baseline identified)'
        else: cl='not identified'
        rows.append(dict(hadm=a['hadm'],variant=vn,tier='prior' if u2 else 'data',n_draws=len(y),ckd=a['ckd'],mi_code=a['mi'],stat=r['stat'],crit=cr,B_ratio=r['ratio'],call=cl))
DM=pd.DataFrame(rows); DM.to_csv(OUT+'/mimic_demo_route_calls.csv',index=False)
tab=DM.groupby(['variant','ckd'])['call'].value_counts().unstack(fill_value=0); print(tab)
print(DM.groupby('variant').hadm.nunique())
print(pd.crosstab([DM.variant,DM.call],DM.mi_code))


# %% ----
pd.set_option('display.width',250); pd.set_option('display.max_columns',20)
print(DM.groupby(['tier','variant','ckd'])['call'].value_counts().unstack(fill_value=0).to_string())
TAUG_F=np.exp(np.linspace(np.log(0.25),np.log(96),110)); PREL_F=np.r_[0,np.exp(np.linspace(np.log(0.02),np.log(60),120))]
def prof_psi(y,t,sig,ke_):
    ka_=brentq(lambda k: np.log(k/ke_)/(k-ke_)-12, ke_*1.01, 5)
    ly=np.log(y); m=y.min(); B=m*BF; P=m*PREL_F
    G=g(TAUG_F[:,None]+t[None,:],ke_,ka_)
    prof=np.empty(len(B))
    for i,b in enumerate(B):
        C=b+P[None,:,None]*G[:,None,:]; prof[i]=(((ly-np.log(C))/sig)**2).sum(-1).min()
    i=prof.argmin(); lb=np.log(B); inset=prof-prof[i]<=3.84
    return lb[i], (lb[inset].max()-lb[inset].min())/3.92, inset[0]
def c_alpha(b,alpha=0.05): return brentq(lambda c: norm.cdf(c-b)-norm.cdf(-c-b)-(1-alpha), 0, b+20)
rng=np.random.default_rng(7); QR=[]
for f,hl in [(None,22.0),('record drift',22.0),('kinetics wrong (true half-life 30 h)',30.0),('assay recalibration ×1.25',22.0)]:
    dq=qsim(rng,400,f if f in ('record drift','assay recalibration ×1.25') else None,hl)
    QR.append(dict(fault=f or 'none',n=len(dq),route1_identified=(~dq.edge).mean(),median_se_route1=dq.se1.median(),
        route1_cover95=(abs(dq.p1-dq.psi)<=1.96*dq.se1).mean(),Q_reject_5pct=(dq.Q>chi2.ppf(0.95,1)).mean(),
        pooled_bias=(dq.pooled-dq.psi).mean(),pooled_cover95=(abs(dq.pooled-dq.psi)<=1.96*dq.se_pooled).mean()))
QR=pd.DataFrame(QR); QR.to_csv(OUT+'/concurrent_validation_Q.csv',index=False); print(QR.round(3).to_string(index=False))


# %% ----
from scipy.stats import norm
from scipy.optimize import brentq
def c_alpha(r,a=0.05):
    return brentq(lambda c: norm.cdf(c-r)-norm.cdf(-c-r)-(1-a), 0, r+20)
rng=np.random.default_rng(20261228); rows=[]
for _ in range(400):
    B=np.exp(rng.normal(MU_POP,TAU_POP)); P=np.exp(rng.normal(np.log(150),0.6)); tau=rng.uniform(12,36)
    hl=rng.uniform(17,27); ke_=np.log(2)/hl; ka_=brentq(lambda k: np.log(k/ke_)/(k-ke_)-12, ke_*1.01, 5)
    y=(B+P*g(tau+TX,ke_,ka_))*np.exp(rng.normal(0,SIG,len(TX)))
    p22,se,edge=prof_psi(y,TX,SIG,np.log(2)/22)
    p17,_,_=prof_psi(y,TX,SIG,np.log(2)/17); p27,_,_=prof_psi(y,TX,SIG,np.log(2)/27)
    b=max(abs(p17-p22),abs(p27-p22)); se=max(se,1e-3); h=se*c_alpha(b/se)
    rows.append(dict(psi=np.log(B),hl=hl,p=p22,se=se,bias_bound=b,half_naive=1.96*se,half_aware=h,edge=edge))
cd=pd.DataFrame(rows)
cd['cover_naive']=(cd.psi-cd.p).abs()<=cd.half_naive
cd['cover_aware']=(cd.psi-cd.p).abs()<=cd.half_aware
s=pd.DataFrame([dict(n=len(cd),cover_naive=cd.cover_naive.mean(),cover_aware=cd.cover_aware.mean(),
  median_half_naive_log=cd.half_naive.median(),median_half_aware_log=cd.half_aware.median(),
  median_bias_bound_log=cd.bias_bound.median(),
  share_aware_ratio_below_1p5=(np.exp(2*cd.half_aware)<1.5).mean(),
  share_aware_ratio_below_2=(np.exp(2*cd.half_aware)<2).mean())])
print(s.T)
cd.to_csv(OUT+'/route1_bias_aware_interval_per_patient.csv',index=False)
s.to_csv(OUT+'/route1_bias_aware_interval.csv',index=False)
