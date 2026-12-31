#!/usr/bin/env python3
"""Paper 2, Table 6: pooled routes against Kreg in AKI (simulation).

psi = log baseline creatinine. Route 1: creatinine and cystatin C at 0, 3, 6, 12, 24 and 48 h after the peak,
with fold change, onset time, both rate constants and the cystatin baseline free. Route 3: one old creatinine,
moved forward by the healthy cohort's mean yearly drift (Route 2, the one nuisance equal for everybody).
Kreg: regression of log baseline creatinine on age, sex and a third covariate in 600 healthy people.
Tiers:
  STRICT (data only): rows of Routes 1, 2 and 3 by maximum likelihood, no population law for psi.
  PRIOR  (prior-assisted): the same rows, population laws for the person-level nuisances, Kreg as prior on psi.
Scenarios: no fault (20 replicates of 400 people); old creatinine 5% too high, baseline half a Kreg SD above
its covariate prediction, creatinine generation falling 20% at onset (10 replicates of 400 each).

Usage: python aki_pooled_routes.py [OUT_DIR]      (about 10 to 20 minutes on four cores)
Writes per-person results (aki_pooled_people.csv.gz) and Table 6 (table6_aki_pooled.csv).
"""
import os, sys
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import multiprocessing as mp
import numpy as np, pandas as pd
from scipy.optimize import least_squares, brentq
from scipy.stats import norm

LN2=np.log(2)
def ols(X,y):
    b,*_=np.linalg.lstsq(X,y,rcond=None); r=y-X@b
    return b, r.std(ddof=X.shape[1])
def drift_cohort(rng,n,dbar,sd_d,sd_e,gap=5.0):
    """n healthy people, two values `gap` years apart: estimate of the shared mean drift and its variance."""
    d=rng.normal(dbar,sd_d,n); y=d*gap+rng.normal(0,sd_e*np.sqrt(2),n)
    s=y/gap; return s.mean(), s.var(ddof=1)/n
def wmean(lp,x):
    w=np.exp(lp-lp.max()); w/=w.sum(); m=(w*x).sum(); return m, np.sqrt(max((w*(x-m)**2).sum(),0)), 1/(w**2).sum()
def eff(J,W,keep=None):
    """Efficient information for column 0 of J with precision matrix W (generalised Schur complement, Eq. 25/28)."""
    I=J.T@W@J
    s=np.sqrt(np.maximum(np.diag(I),1e-300)); s[s<1e-140]=1.0
    I=I/np.outer(s,s)
    if I.shape[0]==1: return I[0,0]*s[0]**2
    e=I[0,0]-I[0,1:]@np.linalg.pinv(I[1:,1:],rcond=1e-13,hermitian=True)@I[1:,0]
    return max(e,0)*s[0]**2 if e>1e-11 else 0.0
def numjac(f,p,h=1e-5):
    J=[]
    for i in range(len(p)):
        a=p.copy();b=p.copy();a[i]+=h;b[i]-=h;J.append((f(a)-f(b))/(2*h))
    return np.array(J).T


class AKI:
    name='aki'; draws=np.array([0,3,6,12,24,48.]); CC,CY=0.03,0.04
    SGF,SGC,SGY,SV=0.115,0.0965,0.20,0.20; SDK=np.hypot(0.115,0.0965)   # 0.150
    GFR0,VC,VY=95*.06,45.,15.; LF=(np.log(.1),np.log(.6)); TAU=(2.,48.)
    SE_OLD=0.062; DBAR=0.008; SDD=0.0105; B_REC=0.05
    coef=np.array([np.log(.70),0.02,0.25,0.02]); Y0=np.log(.85); psig=np.linspace(np.log(.15),np.log(4),657)
    def covX(s,c): return np.column_stack([np.ones(len(c)),c])
    def draw_cov(s,rng,n): return np.column_stack([(rng.normal(62,14,n)-62)/10,rng.integers(0,2,n),(rng.normal(78,14,n)-78)/10])
    def setup(s,rng,nref=600,ncoh=300,M=40000):
        c=s.draw_cov(rng,nref); y=s.covX(c)@s.coef+rng.normal(0,s.SDK,nref); b,sd=ols(s.covX(c),y)
        d,vd=drift_cohort(rng,ncoh,s.DBAR,s.SDD,s.SE_OLD)
        gf=rng.normal(0,s.SGF,M); lf=rng.uniform(*s.LF,M); tau=rng.uniform(*s.TAU,M)
        kc=s.GFR0/s.VC*np.exp(gf+lf-rng.normal(0,s.SV,M)); ky=s.GFR0/s.VY*np.exp(gf+lf-rng.normal(0,s.SV,M))
        return dict(b=b,sd=sd,d=d,vd=vd,gf=gf,lf=lf,sc=s.shape(lf,kc,tau),sy=s.shape(lf,ky,tau))
    def shape(s,lf,k,tau):
        lf,k,tau=map(lambda a:np.asarray(a)[...,None],(lf,k,tau))
        return np.log1p(-(1-np.exp(lf))*np.exp(-k*(tau+s.draws)))
    def person(s,rng,brk=None):
        c=s.draw_cov(rng,1); gf=rng.normal(0,s.SGF); gc=rng.normal(0,s.SGC); gy=rng.normal(0,s.SGY)
        psi=(s.covX(c)@s.coef)[0]+gc-gf+(0.075 if brk=='popshift' else 0); y0=s.Y0+gy-gf
        lf=rng.uniform(*s.LF); tau=rng.uniform(*s.TAU)
        lkc=np.log(s.GFR0/s.VC)+gf+lf-rng.normal(0,s.SV); lky=np.log(s.GFR0/s.VY)+gf+lf-rng.normal(0,s.SV)
        C=psi-lf+s.shape(lf,np.exp(lkc),tau); Z=y0-lf+s.shape(lf,np.exp(lky),tau)
        if brk=='generation':      # creatinine generation falls 20% at onset
            kc=np.exp(lkc); a=np.exp(psi-lf)*.8; C=np.log(a+(np.exp(psi)-a)*np.exp(-kc*(tau+s.draws)))
        yc=C+rng.normal(0,s.CC,6); yy=Z+rng.normal(0,s.CY,6)
        Y=rng.uniform(.25,5); old=psi-rng.normal(s.DBAR,s.SDD)*Y+rng.normal(0,s.SE_OLD)
        if brk=='record': old+=s.B_REC
        return dict(c=c,psi=psi,yc=yc,yy=yy,Y=Y,old=old,true=np.array([psi,lf,np.log(tau),lkc,lky,y0]))
    def rec(s,o,co):
        """Route 3: the old record moved forward by the cohort's mean drift (Route 2), with its variance."""
        v=s.SE_OLD**2+(s.SDD*o['Y'])**2+co['vd']*o['Y']**2
        return o['old']+co['d']*o['Y'], v
    def mu(s,p): return np.concatenate([p[0]-p[1]+s.shape(p[1],np.exp(p[3]),np.exp(p[2])),p[5]-p[1]+s.shape(p[1],np.exp(p[4]),np.exp(p[2]))])
    def infos(s,o,co):
        J=numjac(s.mu,o['true']); return eff(J,np.diag(np.r_[np.full(6,1/s.CC**2),np.full(6,1/s.CY**2)]))
    def ml(s,o,r=None,v=None):
        """Maximum likelihood over all six unknowns, several starts that do not use the truth. Wide numerical box only."""
        lo=np.array([np.log(.02),np.log(.005),np.log(.05),np.log(.0005),np.log(.0005),np.log(.02)]); hi=np.array([np.log(30),-1e-4,np.log(400),np.log(5),np.log(10),np.log(30)])
        y=np.r_[o['yc'],o['yy']]; sd=np.r_[np.full(6,s.CC),np.full(6,s.CY)]
        def res(p):
            e=(s.mu(p)-y)/sd; return e if r is None else np.r_[e,(p[0]-r)/np.sqrt(v)]
        best=None
        for lf in (np.log(.2),np.log(.5)):
            for tau in (5.,20.):
                p0=np.array([o['yc'][-1]+lf if r is None else r,lf,np.log(tau),np.log(.127)+lf,np.log(.38)+lf,o['yy'][-1]+lf])
                q=least_squares(res,np.clip(p0,lo+1e-3,hi-1e-3),bounds=(lo,hi),x_scale=.3,max_nfev=150)
                if best is None or 2*q.cost<best[1]: best=(q.x[0],2*q.cost)
        return best
    def prior(s,o,co,rec=None):
        """Cohort law sampled; creatinine and cystatin generation integrated in closed form."""
        kr=(s.covX(o['c'])@co['b'])[0]
        # log a_c = kr + gc - gf - lf ; psi = kr+gc-gf ; own = shape + a
        base=kr-co['gf']; rc=o['yc']-(base-co['lf'])[:,None]-co['sc']; ry=o['yy']-(s.Y0-co['gf']-co['lf'])[:,None]-co['sy']
        def gm(R,sd,sp,extra=None):
            P=R.shape[1]/sd**2; h=R.sum(1)/sd**2; q=(R*R).sum(1)/sd**2
            if extra is not None: P=P+1/extra[1]; h=h+extra[0]/extra[1]; q=q+extra[0]**2/extra[1]
            V=1/(P+1/sp**2); return V*h,V,-.5*(q-V*h*h)
        ex=None if rec is None else (rec[0]-base,rec[1])
        m,V,l1=gm(rc,s.CC,s.SGC,ex); _,_,l2=gm(ry,s.CY,s.SGY)
        mm,sdw,ess=wmean(l1+l2,base+m); return mm,np.sqrt(sdw**2+V),ess
    def fit(s,o,co):
        r,v=s.rec(o,co); kr=(s.covX(o['c'])@co['b'])[0]; vk=co['sd']**2; I1=s.infos(o,co)
        h1,m1=s.ml(o); hs,ms=s.ml(o,r,v)
        out=dict(Kreg=kr,R1=h1,R3=r,STRICT=hs); out['PRIOR'],out['sd_PRIOR'],out['ess']=s.prior(o,co,(r,v))
        out['PRIOR_norec'],out['sd_PRIOR_norec'],out['ess_norec']=s.prior(o,co)
        out['SHRINK']=(r/v+kr/vk)/(1/v+1/vk); out['Q']=max(ms-m1,0.)
        out.update(I1=I1,v3=v,vk=vk,Ipool=I1+1/v,wrec=(1/v)/(I1+1/v)); return out


def run_rep(a):
    seed, n, brk = a; m = AKI(); rng = np.random.default_rng(seed); co = m.setup(rng); rows = []
    for i in range(n):
        o = m.person(rng, brk); f = m.fit(o, co); f.update(psi=o['psi'], Y=o['Y'], seed=seed, brk=brk or 'none'); rows.append(f)
    return rows

BASE = 8_120_000                                   # seeds as in the paper's run
FAULTS = ['record', 'popshift', 'generation']
B_REC = 0.05                                       # record fault bound for the bias-aware interval

def simulate(out):
    jobs = [(BASE + r, 400, None) for r in range(20)] + [(BASE + 1000*(i+1) + r, 400, b) for i, b in enumerate(FAULTS) for r in range(10)]
    with mp.get_context('fork').Pool(min(4, os.cpu_count() or 1)) as p:
        rows = sum(p.imap_unordered(run_rep, jobs, chunksize=1), [])
    df = pd.DataFrame(rows).sort_values(['brk', 'seed'], kind='stable')
    df.to_csv(os.path.join(out, 'aki_pooled_people.csv.gz'), index=False)
    return df

LABEL = {'R1': ('Route 1 alone', 'Data'), 'R3': ('Old record with cohort drift (Routes 2+3)', 'Data'),
         'STRICT': ('All three routes', 'Data'), 'PRIOR_norec': ('Later data with Kreg, no old record', 'Prior'),
         'SHRINK': ('Old record with Kreg', 'Prior'), 'PRIOR': ('All three routes with Kreg', 'Prior')}
SCEN = {'none': 'No fault', 'record': 'Old creatinine wrong by 5%', 'popshift': 'Baseline above its covariate prediction',
        'generation': 'Creatinine generation falls 20% at onset'}

def table6(df):
    rel = lambda a, p: np.abs(np.expm1(a - p))
    # Clustered bootstrap of the share closer than Kreg (4,000 resamples of whole replicates).
    # The paper's run drew these resamples from one stream (seed 77) shared with two other simulated
    # conditions; their draws are skipped here (BURN) so that the intervals come out identical.
    rng = np.random.default_rng(77)
    BURN = 12
    def row(d, e):
        a = rel(d[e], d.psi).values; b = rel(d['Kreg'], d.psi).values
        s = pd.Series((a < b).astype(float)).groupby(d.seed.values).mean().values
        bs = s[rng.integers(0, len(s), (4000, len(s)))].mean(1)
        return dict(med=np.median(a), kreg=np.median(b), ratio=np.median(a)/np.median(b), share=(a < b).mean(),
                    lo=np.quantile(bs, .025), hi=np.quantile(bs, .975))
    g = np.linspace(0, 12, 1201); cvv = np.array([brentq(lambda c: norm.cdf(c-t)-norm.cdf(-c-t)-.95, 1.9, 16) for t in g])
    out = []
    for b in ['none'] + sorted(FAULTS):
        d = df[df.brk == b]
        sd = 1/np.sqrt(d.Ipool); cov_strict = ((d.STRICT - d.psi).abs() <= 1.96*sd).mean()
        cov_prior = ((d.PRIOR - d.psi).abs() <= 1.96*d.sd_PRIOR).mean()
        for e in ['R1', 'R3', 'STRICT', 'PRIOR', 'PRIOR_norec', 'SHRINK']:
            r = row(d, e)
            out.append(dict(scenario=SCEN[b], fault=b, estimate=e, data_used=LABEL[e][0], tier=LABEL[e][1],
                            median_error=r['med'], kreg_median_error=r['kreg'], ratio_to_kreg=r['ratio'],
                            share_closer=r['share'], share_lo95=r['lo'], share_hi95=r['hi'],
                            coverage95={'STRICT': cov_strict, 'PRIOR': cov_prior}.get(e, np.nan)))
        if b == 'none':
            for _ in range(BURN): rng.integers(0, 20, (4000, 20))
    T = pd.DataFrame(out)
    order = ['R1', 'R3', 'STRICT', 'PRIOR_norec', 'SHRINK', 'PRIOR']
    T['o'] = T.estimate.map(order.index); T['s'] = T.fault.map(['none', 'record', 'popshift', 'generation'].index)
    return T.sort_values(['s', 'o']).drop(columns=['o', 's'])

if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else 'out'; os.makedirs(out, exist_ok=True)
    df = simulate(out)
    T = table6(df); T.to_csv(os.path.join(out, 'table6_aki_pooled.csv'), index=False)
    pd.set_option('display.width', 220); print(T.round(3).to_string(index=False))
