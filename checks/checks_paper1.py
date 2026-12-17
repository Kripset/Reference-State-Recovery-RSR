"""Numerical checks of the closed forms in Paper 1 (seed 20261217).
Run: python checks_paper1.py  -> writes checks_paper1.json
Needs numpy and scipy."""
import numpy as np, json
from scipy.integrate import quad
rng=np.random.default_rng(20261217)
out={}
def hurwitz(A): return np.max(np.linalg.eigvals(A).real)<0

# Theorem 3(b): explicit Hurwitz construction with A m = -g
ok=0;N=2000
for _ in range(N):
    p=rng.integers(2,7); m=rng.normal(size=p); g=rng.normal(size=p)
    Q,_=np.linalg.qr(np.column_stack([m,g,rng.normal(size=(p,p-2))]))
    mc=Q.T@m; gc=Q.T@g
    B=np.column_stack([mc[:2],gc[:2]])
    al,be=rng.uniform(0.1,3),-rng.uniform(0.1,3)
    M2=np.array([[0,al],[-1,be]])
    A2=B@M2@np.linalg.inv(B)
    Ac=-np.eye(p); Ac[:2,:2]=A2
    A=Q@Ac@Q.T
    ok+= hurwitz(A) and np.allclose(A@m,-g)
out['gauge_construction_success']=f"{ok}/{N}"
out['p1_rule']="m*g>0 required (A=-g/m<0)"

# Theorem 9(c): angle law against Monte Carlo
rat=[]
for _ in range(40):
    n=8; a=np.abs(rng.normal(size=n)); b=np.abs(rng.normal(size=n))+rng.uniform(0,2)*a
    g_,x0,s=1.3,5.0,0.05
    X=np.column_stack([a,b]); al,be=g_*x0,g_
    S1,S2=al*np.linalg.norm(a),be*np.linalg.norm(b); c=a@b/np.linalg.norm(a)/np.linalg.norm(b)
    f=s**2*(1/S1**2+1/S2**2+2*c/(S1*S2))/(1-c**2)
    Y=(X@[al,be])[None,:]+s*rng.normal(size=(20000,n))
    est=np.linalg.lstsq(X,Y.T,rcond=None)[0]; xh=est[0]/est[1]
    rat.append(np.var(xh/x0)/f)
out['angle_law_ratio_median_min_max']=[float(np.median(rat)),float(min(rat)),float(max(rat))]
# Corollary 10
S1,S2=1.0,0.7; cs=np.linspace(0,0.99,200)
fv=(1/S1**2+1/S2**2+2*cs/(S1*S2))/(1-cs**2)
out['angle_f_increasing_on_0_1']=bool(np.all(np.diff(fv)>0))

# Theorem 11: kernel memory
L=120.; ts=np.linspace(0,L,7)
kern=lambda s:(2/L)*(1-s/L)*(s<=L)
Kbar=[quad(kern,T,L)[0] if T<L else 0 for T in ts]
out['triangular_preshare_max_abs_err']=float(np.max(np.abs(np.array(Kbar)-(1-ts/L)**2)))
T=np.array([5,10,20,30,45,60.]); Kb=(1-T/L)**2; xp=7.0; P=xp*(1-Kb)
out['flat_path_rank']=int(np.linalg.matrix_rank(np.column_stack([np.ones_like(T),Kb,P]),tol=1e-9))
P2=np.array([quad(lambda s:kern(s)*(7+2*np.sin((t-s)/9)),0,t)[0] for t in T])
out['varying_path_rank']=int(np.linalg.matrix_rank(np.column_stack([np.ones_like(T),Kb,P2])))
lam=0.05; sd=[]
for T0 in [0,10,20,40]:
    Tt=T0+np.arange(0,14,2.); sd.append(1/np.linalg.norm(np.exp(-lam*Tt)))
out['exp_kernel_sd_ratio_vs_e^{lamT}']=[float(sd[i]/sd[0]/np.exp(lam*t)) for i,t in enumerate([0,10,20,40])]

# Theorem 12: shared gain cancels
kap=rng.uniform(0.2,5,1000); x0=rng.uniform(3,10,1000); a1,b1,b2=0.8,0.3,0.5
y1=kap*(a1*x0+b1); y2=kap*b2
out['stamp_max_err']=float(np.max(np.abs((b2*y1/y2-b1)/a1-x0)))

# Theorem 8(c): drift with known start, phi = s^1.5
errs=[]
for _ in range(500):
    p=4; A=-np.eye(p)*rng.uniform(1,3)+0.3*rng.normal(size=(p,p))
    while not hurwitz(A): A=A-np.eye(p)
    g=rng.normal(size=p); m0=-np.linalg.solve(A,g)
    G=0.1*rng.normal(size=(p,p)); h=0.1*rng.normal(size=p); alpha=1.5
    s1,s2=0.5,1.0; Ap=lambda s:A+s**alpha*G; gp=lambda s:g+s**alpha*h
    Gd=Ap(s2)-Ap(s1); hd=gp(s2)-gp(s1); c=s1**alpha/(s2**alpha-s1**alpha)
    mh=-np.linalg.solve(Ap(s1)-c*Gd,gp(s1)-c*hd); errs.append(np.linalg.norm(mh-m0)/np.linalg.norm(m0))
out['route1_drift_max_relerr']=float(max(errs))

# Theorem 15(b): MSE gain = tr Cov E[m0|y]
p=3; n=400000; Sx=np.diag([1,2,0.5]); H=rng.normal(size=(2,3)); Se=0.3*np.eye(2)
m=rng.multivariate_normal(np.zeros(p),Sx,n); y=m@H.T+rng.multivariate_normal(np.zeros(2),Se,n)
K=Sx@H.T@np.linalg.inv(H@Sx@H.T+Se); post=y@K.T
out['route2_gain_mc_vs_theory']=[float(np.mean(np.sum(m**2,1))-np.mean(np.sum((m-post)**2,1))),float(np.trace(K@H@Sx))]
# Theorem 16(b)
tau=0.1; I=150.; psi=rng.normal(0,tau,n); z=psi+rng.normal(0,1/np.sqrt(I),n)
post=z*tau**2/(tau**2+1/I)
out['claimB_rmse_ratio_mc_vs_theory']=[float(np.sqrt(np.mean((post-psi)**2))/tau),float((1+tau**2*I)**-0.5)]

# Theorem 18(b): counting-rule diameter
viol=0
for _ in range(2000):
    p=4; C=rng.normal(size=(p,p)); tau=0.1; d1,d2=rng.normal(size=p),rng.normal(size=p)
    d1*=tau*rng.uniform()/np.linalg.norm(d1); d2*=tau*rng.uniform()/np.linalg.norm(d2)
    m1=np.linalg.solve(C,d1); m2=np.linalg.solve(C,d2)
    viol+= np.linalg.norm(m1-m2) > 2*tau/np.linalg.svd(C,compute_uv=False)[-1]+1e-12
out['route3_diam_violations']=f"{viol}/2000"

# Draft 2 additions (seed 20261218)
rng=np.random.default_rng(20261218)
L=120.; T=np.array([5,10,20,30,45,60.]); Kb=(1-T/L)**2; x1=7.0; P=x1*(1-Kb)
def spread(x0,kappa=1.0,c=0.3):
    X=np.column_stack([np.ones_like(T),Kb,P]); v=np.linalg.svd(X)[2][-1]
    par=np.array([c,kappa*x0,kappa])
    return float(np.ptp([(par[1]+t*v[1])/(par[2]+t*v[2]) for t in [-0.3,-0.1,0.1,0.3]]))
out['flat_path_x0_spread_x0=5_vs_x0=x1']=[spread(5.0),spread(7.0)]
ok=0
for _ in range(5000):
    J1=rng.normal(size=(6,3)); J2=rng.normal(size=(5,3))
    eff=lambda I: I[0,0]-I[0,1:]@np.linalg.solve(I[1:,1:],I[1:,0])
    I1,I2=J1.T@J1,J2.T@J2; ok+= eff(I1+I2)>=eff(I1)+eff(I2)-1e-10
out['schur_superadditive']=f"{ok}/5000"
a=np.abs(rng.normal(size=8)); b=np.abs(rng.normal(size=8)); g_,x0,s=1.3,-5.0,0.05
X=np.column_stack([a,b]); al,be=g_*x0,g_
S1,S2=al*np.linalg.norm(a),be*np.linalg.norm(b); c=a@b/np.linalg.norm(a)/np.linalg.norm(b)
f=s**2*(1/S1**2+1/S2**2+2*c/(S1*S2))/(1-c**2)
Y=(X@[al,be])[None,:]+s*rng.normal(size=(40000,8)); est=np.linalg.lstsq(X,Y.T,rcond=None)[0]
out['angle_law_negative_x0_ratio']=float(np.var(est[0]/est[1]/x0)/f)

json.dump(out,open('checks_paper1.json','w'),indent=1); print(out)
