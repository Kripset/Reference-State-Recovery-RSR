"""Structural channel with a cohort prior, tested under misspecification.
Channel assumes the threshold-linear secretion form; the simulated truth uses saturating secretion."""
import json,numpy as np
from scipy.optimize import brentq
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
p1,p2,p3,n,gam,h,Ib,Gb=0.03,0.02,1.5e-4,0.25,0.05,70.0,7.0,90.0
Xb=p3*(gam*(Gb-h)/n)/p2; P=(p1+Xb)*Gb
Kc=60.0
rg=np.random.default_rng(12)
# ---- channel (assumed form), vectorised
def eq_assumed(a1,a3,g):
    k=a3*g/(n*p2); b=a1-k*h; c=-P
    G=(-b+np.sqrt(b*b-4*k*c))/(2*k); X=k*(G-h); I=Ib+g*(G-h)/n
    return G,X,I
def decay_assumed(a1,a3,g,G,X):
    N=len(G); J=np.zeros((N,3,3))
    J[:,0,0]=-(a1+X); J[:,0,1]=-G; J[:,1,1]=-p2; J[:,1,2]=a3; J[:,2,0]=g; J[:,2,2]=-n
    ev=np.linalg.eigvals(J); return np.min(np.abs(ev.real),axis=1)
# ---- simulated truth (saturating secretion), scalar solves
def true_eq(a1,a3,g):
    s=lambda x: x/(1+x/Kc)
    f=lambda G:P-(a1+(a3/p2)*(g/n)*s(G-h))*G
    G=brentq(f,h+1e-6,600); x=G-h; I=Ib+g*s(x)/n; X=(a3/p2)*(I-Ib)
    ds=1/(1+x/Kc)**2
    J=np.array([[-(a1+X),-G,0],[0,-p2,a3],[g*ds,0,-n]])
    return np.array([G,X,I]),np.min(np.abs(np.linalg.eigvals(J).real))
# ---- prior for the channel: cohort-informed but imperfect (mean shifted +5%, spread 0.15)
NP=1_000_000
z=np.exp(rg.normal(0.05,0.15,(NP,3)))
a=rg.uniform(0,0.8,NP); b=rg.uniform(0,0.8,NP)
q1,q3,qg=p1*z[:,0],p3*z[:,1],gam*z[:,2]
G0,X0,I0=eq_assumed(q1,q3,qg)
Ga,Xa,Ia=eq_assumed(q1,q3*(1-a),qg*(1-b))
dec=decay_assumed(q1,q3*(1-a),qg*(1-b),Ga,Xa)
ok=np.isfinite(G0)&np.isfinite(Ga)&np.isfinite(dec)&(dec>0)
G0,I0,Ga,Xa,Ia,dec=[v[ok] for v in (G0,I0,Ga,Xa,Ia,dec)]
sets={ 'equilibrium (G, I)':(['G','I'],),
       'plus decay rate':(['G','I','D'],),
       'plus decay rate and X':(['G','I','X','D'],)}
sig=dict(G=0.01,I=0.01,X=0.05,D=0.10)
F=dict(G=np.log(Ga),I=np.log(Ia),X=np.log(Xa),D=np.log(dec))
trees={nm:cKDTree(np.stack([F[c]/(2*sig[c]) for c in cols[0]],1)) for nm,cols in sets.items()}
# ---- held-out truth
NT=500; recs=[]
while len(recs)<NT:
    zt=np.exp(rg.normal(0,0.10,3)); u=rg.beta(2,3)*0.95+0.02
    qh=(p1*zt[0],p3*zt[1],gam*zt[2]); qa=(qh[0],qh[1]*(1-0.5*u),qh[2]*(1-0.6*u))
    try:
        m0,_=true_eq(*qh); ma,dc=true_eq(*qa)
    except ValueError: continue
    recs.append(dict(u=u,m0=m0,ma=ma,dec=dc))
res={}; K=1500
detail={}
for nm,cols in sets.items():
    cov=[];wid=[];err=[];cov_I=[]
    ints=[]
    for r in recs:
        obs=dict(G=np.log(r['ma'][0])+rg.normal(0,sig['G']),I=np.log(r['ma'][2])+rg.normal(0,sig['I']),
                 X=np.log(r['ma'][1])+rg.normal(0,sig['X']),D=np.log(r['dec'])+rg.normal(0,sig['D']))
        q=np.array([obs[c]/(2*sig[c]) for c in cols[0]])
        _,idx=trees[nm].query(q,k=K)
        g=G0[idx]; lo,med,hi=np.quantile(g,[0.025,0.5,0.975])
        cov.append(lo<=r['m0'][0]<=hi); wid.append((hi-lo)/r['ma'][0]); err.append(abs(med-r['m0'][0])/r['m0'][0])
        ii=I0[idx]; l2,h2=np.quantile(ii,[0.025,0.975]); cov_I.append(l2<=r['m0'][2]<=h2)
        ints.append((r['m0'][0],r['ma'][0],lo,med,hi,r['u']))
    res[nm]=dict(coverage_G=float(np.mean(cov)),coverage_I=float(np.mean(cov_I)),median_rel_width_G=float(np.median(wid)),
                 median_abs_err_G=float(np.median(err)))
    detail[nm]=ints
plug=[abs(r['ma'][0]-r['m0'][0])/r['m0'][0] for r in recs]
out=dict(n_prior=int(len(G0)),n_test=NT,k_neighbours=K,plugin_median_abs_err_G=float(np.median(plug)),
         plugin_q90_abs_err_G=float(np.quantile(plug,.9)),results=res,
         true_G0_median=float(np.median([r['m0'][0] for r in recs])))
# by severity tercile for the best set
best='plus decay rate'
d=np.array(detail[best]); u=d[:,5]
ter=[]
for lo_,hi_ in ((0,.33),(.33,.66),(.66,1.01)):
    m=(u>=lo_)&(u<hi_); cov=np.mean((d[m,2]<=d[m,0])&(d[m,0]<=d[m,4])); w=np.median((d[m,4]-d[m,2])/d[m,1])
    pe=np.median(np.abs(d[m,1]-d[m,0])/d[m,0]); ce=np.median(np.abs(d[m,3]-d[m,0])/d[m,0])
    ter.append(dict(coverage=float(cov),median_width=float(w),plugin_err=float(pe),channel_err=float(ce)))
out['by_severity_tercile_decay']=ter
json.dump(out,open('out/results12.json','w'),indent=1); print(json.dumps(out,indent=1))
# figure
fig,ax=plt.subplots(1,2,figsize=(10,3.9))
dd=np.array(detail[best]); o=np.argsort(dd[:,1]/dd[:,0]); sel=o[::5][:100]
x=np.arange(len(sel))
ax[0].fill_between(x,dd[sel,2]/dd[sel,0],dd[sel,4]/dd[sel,0],color='#9db8d6',alpha=.6,label='channel 95% interval')
ax[0].plot(x,dd[sel,1]/dd[sel,0],'.',color='#8b4a1f',ms=4,label='current state (plug-in)')
ax[0].axhline(1,color='k',lw=.8,ls=':',label='true healthy value')
ax[0].set_xlabel('held-out persons, sorted by severity of glucose shift');ax[0].set_ylabel('glucose / true healthy glucose');ax[0].legend(fontsize=7,frameon=False)
ax[0].set_title('Structural channel under misspecification',fontsize=10)
names=list(res.keys()); wv=[res[k]['median_rel_width_G']*100 for k in names]; cv=[res[k]['coverage_G']*100 for k in names]
b=ax[1].bar(range(3),wv,color=['#8b8b8b','#2a8c7a','#1f6f8b'],width=.55)
for i,(w,c) in enumerate(zip(wv,cv)): ax[1].text(i,w+.3,f"width {w:.1f}%\ncoverage {c:.0f}%",ha='center',fontsize=8)
ax[1].set_xticks(range(3));ax[1].set_xticklabels(['G and I\nat equilibrium','plus decay\nrate','plus decay rate\nand insulin action'],fontsize=8)
ax[1].set_ylabel('median interval width (% of current glucose)');ax[1].set_ylim(0,max(wv)*1.35);ax[1].set_title('Width by evidence used',fontsize=10)
for a_ in ax:
    for s in('top','right'):a_.spines[s].set_visible(False)
plt.tight_layout();plt.savefig('out/fig_channel.png',dpi=200)
