import numpy as np, json
from scipy.optimize import fsolve
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
k1,SI0,ki,G50=0.008,0.0006,0.1,6.0
Gp=(k1+SI0*10)*5.0
h=lambda G:G*G/(G*G+G50**2)
beta0=10*ki/h(5.0)
def par(u,sI=0.6,sb=0.5): return SI0*(1-sI*u), beta0*(1-sb*u)
def f(m,SI,be):
    G,I=m; return np.array([Gp-(k1+SI*I)*G, be*h(G)-ki*I])
def jac(m,SI,be,e=1e-6):
    J=np.zeros((2,2))
    for j in range(2):
        d=np.zeros(2);d[j]=e; J[:,j]=(f(m+d,SI,be)-f(m-d,SI,be))/(2*e)
    return J
def eq(SI,be): return fsolve(lambda m:f(m,SI,be),[5,10],xtol=1e-12)
S=np.diag([5.0,10.0])           # population reference scale (unit normalisation)
Si=np.linalg.inv(S)
m0=eq(*par(0)); A0=Si@jac(m0,*par(0))@S; m0t=Si@m0
def case(u,rho_mult=1.0,rho=None):
    SI,be=par(u); ma=eq(SI,be); Ap=Si@jac(ma,SI,be)@S; mat=Si@ma
    assert np.all(np.linalg.eigvals(Ap).real<0)
    D=Ap-A0; rt=np.linalg.norm(D,2); r=rt*rho_mult if rho is None else rho
    sig=np.linalg.svd(Ap,compute_uv=False).min(); xi=r/sig
    res=np.linalg.norm(Ap@(m0t-mat)); contained=res<=r*np.linalg.norm(m0t)
    # exact offset b = A' m_a - A0 m0 (zero if A3 held)
    b=Ap@mat-A0@m0t
    dist=np.linalg.norm(m0t-mat)/np.linalg.norm(mat)
    return dict(u=u,rho_true=rt,xi=xi,contained=bool(contained),margin=res/(rt*np.linalg.norm(m0t)) if rt>0 else 0,
      offset_over_g=np.linalg.norm(b)/np.linalg.norm(Ap@mat),dist=dist,
      bound=(xi/(1-xi) if xi<1 else None),G_rise=ma[0]/m0[0]-1)
us=np.round(np.arange(0.05,0.951,0.05),2)
rows={m:[case(u,m) for u in us] for m in (1.0,0.7,0.5)}
base=rows[1.0]
# cohort: severities beta-distributed; rho = 95th pct of cohort true norms, applied to everyone
rng=np.random.default_rng(8); U=rng.beta(2,3,2000)*0.95+0.02
cs=[case(u) for u in U]; rhos=np.array([c['rho_true'] for c in cs]); rho95=np.quantile(rhos,0.95)
coh=[case(u,rho=rho95) for u in U]
out=dict(severity=list(map(float,us)),
 coverage_true_rho={str(m):float(np.mean([c['contained'] for c in rows[m]])) for m in rows},
 first_fail_true_rho=next((c['u'] for c in base if not c['contained']),None),
 margin=[c['margin'] for c in base],offset_over_g=[c['offset_over_g'] for c in base],
 xi=[c['xi'] for c in base],dist=[c['dist'] for c in base],bound=[c['bound'] for c in base],
 G_rise=[c['G_rise'] for c in base],
 cohort=dict(n=len(U),rho95=float(rho95),coverage=float(np.mean([c['contained'] for c in coh])),
   coverage_where_xi_lt1=float(np.mean([c['contained'] for c in coh if c['xi']<1])),
   frac_xi_ge1=float(np.mean([c['xi']>=1 for c in coh])),
   coverage_by_tercile=[float(np.mean([c['contained'] for c,u in zip(coh,U) if lo<=u<hi])) for lo,hi in ((0,.33),(.33,.66),(.66,1))],
   median_dist=float(np.median([c['dist'] for c in coh]))),
 m0=list(map(float,m0)))
json.dump(out,open('out/results8.json','w'),indent=1,default=float)
print(json.dumps({k:v for k,v in out.items() if k not in('margin','offset_over_g','xi','dist','bound','G_rise','severity')},indent=1,default=float))
print('margin',np.round(out['margin'],2));print('offset',np.round(out['offset_over_g'],3));print('xi',np.round(out['xi'],2));print('dist',np.round(out['dist'],3));print('Grise',np.round(out['G_rise'],2))
fig,ax=plt.subplots(1,2,figsize=(10,3.9))
ax[0].plot(us,out['margin'],'-o',ms=3,color='#1f6f8b');ax[0].axhline(1,color='#b33',ls='--',lw=1)
ax[0].set_xlabel('severity of alteration (0 to 1)');ax[0].set_ylabel('‖r(m₀)‖ / (ρ‖m₀‖)');ax[0].set_title('Containment margin (contained when below 1)',fontsize=10)
ax[1].plot(us,out['offset_over_g'],'-o',ms=3,color='#8b4a1f',label='offset ‖b‖ / ‖g‖ (zero if A3 held)')
ax[1].plot(us,out['dist'],'-s',ms=3,color='#2a8c7a',label='true distance, plug-in to reference')
ax[1].set_xlabel('severity of alteration (0 to 1)');ax[1].legend(fontsize=8,frameon=False);ax[1].set_title('Size of the A3 violation',fontsize=10)
for a in ax:
    for s in('top','right'):a.spines[s].set_visible(False)
plt.tight_layout();plt.savefig('out/fig_bergman.png',dpi=200)
