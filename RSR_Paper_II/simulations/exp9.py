"""Bergman-type minimal model with tonic secretion: published structure (Bergman et al. 1979, 1981),
representative parameters, no subject fitted. Cohort-estimated rho with estimation noise on the dynamics matrices."""
import numpy as np, json
from scipy.optimize import fsolve
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
p1,p2,p3,n,gam,h,Ib,Gb=0.03,0.02,1.5e-4,0.25,0.05,70.0,7.0,90.0
Xb=p3*(gam*(Gb-h)/n)/p2; P=(p1+Xb)*Gb
def f(m,q):
    G,X,I=m; a1,a3,g,pf=q
    return np.array([P*pf-(a1+X)*G, -p2*X+a3*(I-Ib), -n*(I-Ib)+g*(G-h)])
# q = (p1, p3, gamma, production factor)
q0=(p1,p3,gam,1.0)
def jac(m,q,e=1e-6):
    J=np.zeros((3,3))
    for j in range(3):
        d=np.zeros(3);d[j]=e; J[:,j]=(f(m+d,q)-f(m-d,q))/(2*e)
    return J
def eq(q): return fsolve(lambda m:f(m,q),[Gb,Xb,Ib+4],xtol=1e-12)
m0=eq(q0); assert abs(m0[0]-Gb)<1e-6
S=np.diag(m0); Si=np.linalg.inv(S)
def sysmat(q):
    m=eq(q); return m, Si@jac(m,q)@S, Si@m
def person(rng,u,sI=0.6,sb=0.5,het=0.10):
    z=np.exp(rng.normal(0,het,3))
    qh=(p1*z[0],p3*z[1],gam*z[2],1.0)
    qa=(qh[0],qh[1]*(1-sI*u),qh[2]*(1-sb*u),1.0)
    return qh,qa
def case(qh,qa):
    mh=eq(qh); mA=eq(qa)
    # healthy and altered scaled systems; production P fixed so g unchanged in the model (offset arises through nonlinearity)
    A0=Si@jac(mh,qh)@S; Ap=Si@jac(mA,qa)@S
    return Si@mh, Si@mA, A0, Ap
def stable(A): return np.all(np.linalg.eigvals(A).real<0)
rng=np.random.default_rng(9)
def draw(N):
    U=rng.beta(2,3,N)*0.95+0.02
    rows=[]
    for u in U:
        qh,qa=person(rng,u)
        m0t,mat,A0,Ap=case(qh,qa)
        if not (stable(A0) and stable(Ap)): continue
        rows.append(dict(u=u,m0=m0t,ma=mat,A0=A0,Ap=Ap))
    return rows
train=draw(400); test=draw(2000)
def dnorm(r): return np.linalg.norm(r['Ap']-r['A0'],2)
rho_true_tr=np.array([dnorm(r) for r in train]); rho_true_te=np.array([dnorm(r) for r in test])
res={}
def run(sig,q_level,rep=5):
    out=[];xi_l=[];wid=[];tercile=[[],[],[]]
    cover=[];frac_unb=[];rhohat=[]
    for _ in range(rep):
        # estimated matrices carry iid Gaussian entry noise of sd sig (relative to unit-scaled variables)
        est=lambda M: M+rng.normal(0,sig,M.shape)
        dtr=np.array([np.linalg.norm(est(r['Ap'])-est(r['A0']),2) for r in train])
        rh=np.quantile(dtr,q_level)
        epsA=2*np.sqrt(3)*sig*1.0   # allowance for the held-out person's own estimation error (Gaussian norm scale)
        reff=rh+epsA
        for r in test:
            Aph=est(r['Ap'])
            sg=np.linalg.svd(Aph,compute_uv=False).min(); xi=reff/sg
            resid=np.linalg.norm(Aph@(r['m0']-r['ma']))
            ok=resid<=reff*np.linalg.norm(r['m0'])
            cover.append(ok); frac_unb.append(xi>=1)
            if xi<1: wid.append(2*xi/(1-xi))
            k=0 if r['u']<.33 else (1 if r['u']<.66 else 2); tercile[k].append(ok)
        rhohat.append(rh)
    return dict(coverage=float(np.mean(cover)),frac_unbounded=float(np.mean(frac_unb)),
        median_width_where_bounded=float(np.median(wid)) if wid else None,
        rho_hat=float(np.mean(rhohat)),by_tercile=[float(np.mean(t)) for t in tercile])
grid={}
for sig in (0.0,0.005,0.01,0.02):
    for ql in (0.95,0.99):
        grid[f"sig={sig},q={ql}"]=run(sig,ql)
# oracle per-person true rho (what the paper's worked cases use)
orac=np.mean([np.linalg.norm(r['Ap']@(r['m0']-r['ma']))<=np.linalg.norm(r['Ap']-r['A0'],2)*np.linalg.norm(r['m0']) for r in test])
# offset size and distance
off=[np.linalg.norm(r['Ap']@r['ma']-r['A0']@r['m0'])/np.linalg.norm(r['Ap']@r['ma']) for r in test]
dist=[np.linalg.norm(r['m0']-r['ma'])/np.linalg.norm(r['ma']) for r in test]
# severity sweep for one typical person (no heterogeneity)
us=np.round(np.arange(0.05,0.951,0.05),2); sweep=[]
for u in us:
    qh,qa=person(np.random.default_rng(0),u,het=0.0)
    m0t,mat,A0,Ap=case(qh,qa); rt=np.linalg.norm(Ap-A0,2); sg=np.linalg.svd(Ap,compute_uv=False).min()
    sweep.append(dict(u=float(u),xi=float(rt/sg),G=float(eq(qa)[0]),margin=float(np.linalg.norm(Ap@(m0t-mat))/(rt*np.linalg.norm(m0t))),
      offset=float(np.linalg.norm(Ap@mat-A0@m0t)/np.linalg.norm(Ap@mat)),dist=float(np.linalg.norm(m0t-mat)/np.linalg.norm(mat))))
out=dict(n_train=len(train),n_test=len(test),rho_true_q95=float(np.quantile(rho_true_tr,.95)),rho_true_q99=float(np.quantile(rho_true_tr,.99)),
  rho_true_max_test=float(rho_true_te.max()),oracle_coverage=float(orac),offset_median=float(np.median(off)),offset_max=float(np.max(off)),
  dist_median=float(np.median(dist)),grid=grid,sweep=sweep,G_healthy=float(m0[0]),
  G_alt_range=[min(s['G'] for s in sweep),max(s['G'] for s in sweep)])
json.dump(out,open('out/results9.json','w'),indent=1)
print(json.dumps({k:v for k,v in out.items() if k!='sweep'},indent=1))
print([ (s['u'],round(s['xi'],2),round(s['G'],0),round(s['margin'],2),round(s['offset'],2)) for s in sweep])
fig,ax=plt.subplots(1,2,figsize=(10,3.9))
ax[0].plot([s['u'] for s in sweep],[s['xi'] for s in sweep],'-o',ms=3,color='#1f6f8b');ax[0].axhline(1,color='#b33',ls='--',lw=1)
ax[0].set_xlabel('severity of alteration (0 to 1)');ax[0].set_ylabel('ξ = ρ / σ_min(A′)');ax[0].set_title('Guarantee ratio at the true ρ (bounded below 1)',fontsize=10)
ax2=ax[1]
for ql,c in ((0.95,'#8b4a1f'),(0.99,'#2a8c7a')):
    sg=[0.0,0.005,0.01,0.02]; ax2.plot(sg,[grid[f"sig={s},q={ql}"]['coverage'] for s in sg],'-o',ms=3,color=c,label=f'ρ̂ at cohort quantile {ql}')
ax2.set_xlabel('entry noise in estimated matrices (sd)');ax2.set_ylabel('coverage of held-out persons');ax2.set_ylim(0,1.02);ax2.legend(fontsize=8,frameon=False)
ax2.set_title('Coverage with ρ estimated from a cohort',fontsize=10)
for a in ax:
    for s in('top','right'):a.spines[s].set_visible(False)
plt.tight_layout();plt.savefig('out/fig_bergman2.png',dpi=200)
