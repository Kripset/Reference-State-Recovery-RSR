"""Numerical checks of the closed forms in Paper 1 (seed 20261217).
Run: python checks_paper1.py  -> writes checks_paper1.json
Needs numpy and scipy. Seeds 20261217, 20261218 (draft 2), 20261219 (drafts 3 and 4)."""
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

# Draft 3 additions: routes working together (seed 20261219)
rng=np.random.default_rng(20261219)
def schur(I,q):
    return I[:q,:q]-I[:q,q:]@np.linalg.pinv(I[q:,q:])@I[q:,:q]
# Lemma 8.1: kernel condition <=> Schur complement positive definite (random rank-deficient Jacobians)
agree=0;N=0
for _ in range(3000):
    q=rng.integers(1,4); d=q+rng.integers(1,4); n=rng.integers(2,8); r=rng.integers(1,min(n,d)+1)
    J=rng.normal(size=(n,r))@rng.normal(size=(r,d))
    if rng.uniform()<0.5: J[:,:q]=J[:,q:]@rng.normal(size=(d-q,q))*(rng.uniform()<0.5)+J[:,:q]*(rng.uniform()<0.5)
    U,sv,Vt=np.linalg.svd(J); rk=int(np.sum(sv>1e-9*max(1,sv[0]) )) if sv.size else 0
    Nk=Vt[rk:].T
    if rk and sv[rk-1]<1e-4*sv[0]: continue  # skip ill-conditioned draws where numerical rank is ambiguous
    N+=1
    kern_ok = (Nk.shape[1]==0) or np.linalg.norm(Nk[:q,:])<1e-7 or np.linalg.matrix_rank(Nk[:q,:],tol=1e-7)==0
    S=schur(J.T@J,q); schur_ok=np.min(np.linalg.eigvalsh((S+S.T)/2))>1e-9
    agree+= kern_ok==schur_ok
out['lemma_kernel_vs_schur_agree_well_conditioned']=f"{agree}/{N}"
# Theorem 8.2: complementary routes, none identifies alone, pool does (no shared nuisance, matrix target)
ok=0;N=2000
for _ in range(N):
    q=4; k1=rng.integers(1,q); B=np.linalg.qr(rng.normal(size=(q,q)))[0]
    J1=rng.normal(size=(6,k1))@B[:,:k1].T; J2=rng.normal(size=(6,q-k1))@B[:,k1:].T
    I1,I2=J1.T@J1,J2.T@J2
    e=lambda I: np.min(np.linalg.eigvalsh(I))
    ok+= e(I1)<1e-9 and e(I2)<1e-9 and e(I1+I2)>1e-6
out['complementary_each_singular_pool_pd']=f"{ok}/{N}"
# shared nuisance example: y1=psi+c, y2=c
s1,s2=0.3,0.4; n=200000; psi=1.7; c=rng.normal(size=n)
y1=psi+c+s1*rng.normal(size=n); y2=c+s2*rng.normal(size=n)
J=np.array([[1,1],[0,1.]]); Sig=np.diag([s1**2,s2**2]); I=J.T@np.linalg.inv(Sig)@J
I1=np.array([[1,1],[1,1.]])/s1**2; I2=np.array([[0,0],[0,1.]])/s2**2
out['shared_nuisance_eff_info_route1_route2_pool']=[float(schur(I1,1)[0,0]),float(schur(I2,1)[0,0]),float(schur(I,1)[0,0]),1/(s1**2+s2**2)]
out['shared_nuisance_var_mc_vs_theory']=[float(np.var(y1-y2)),s1**2+s2**2]
# Theorem 8.3: concurrent validation statistic
K,q,R=3,2,100000
Vs=[]; 
for k in range(K):
    M=rng.normal(size=(q,q)); Vs.append(M@M.T+0.2*np.eye(q))
def Qstat(Z,Vs,beta=None):
    W=[np.linalg.inv(V) for V in Vs]; Ws=sum(W); Vp=np.linalg.inv(Ws)
    th=np.einsum('ij,rj->ri',Vp,sum(np.einsum('ij,rj->ri',W[k],Z[k]) for k in range(len(Vs))))
    return sum(np.einsum('ri,ij,rj->r',Z[k]-th,W[k],Z[k]-th) for k in range(len(Vs))),th,Vp
psi0=np.array([1.,-2.])
Z=[psi0+rng.multivariate_normal(np.zeros(q),Vs[k],R) for k in range(K)]
Q,th,Vp=Qstat(Z,Vs)
from scipy import stats
out['validation_Q_mean_df4']=float(Q.mean())
out['validation_Q_reject_rate_at_0.05']=float(np.mean(Q>stats.chi2.ppf(0.95,(K-1)*q)))
out['pooled_cov_mc_vs_theory_trace']=[float(np.trace(np.cov(th.T))),float(np.trace(Vp))]
d=Z[0][:5]-Z[1][:5]; Q2,_,_=Qstat([Z[0][:5],Z[1][:5]],Vs[:2])
out['two_route_identity_maxerr']=float(np.max(np.abs(Q2-np.einsum('ri,ij,rj->r',d,np.linalg.inv(Vs[0]+Vs[1]),d))))
beta=np.array([0.8,0.5]); Zb=[Z[0]+beta,Z[1],Z[2]]; Qb,_,_=Qstat(Zb,Vs)
W=[np.linalg.inv(V) for V in Vs]; bb=[beta,np.zeros(q),np.zeros(q)]; bbar=np.linalg.solve(sum(W),sum(W[k]@bb[k] for k in range(K)))
lam=sum((bb[k]-bbar)@W[k]@(bb[k]-bbar) for k in range(K))
out['validation_noncentral_mean_mc_vs_df_plus_lambda']=[float(Qb.mean()),float((K-1)*q+lam)]
Zc=[Z[k]+beta for k in range(K)]; Qc,thc,_=Qstat(Zc,Vs)
out['common_bias_reject_rate_and_pooled_bias']=[float(np.mean(Qc>stats.chi2.ppf(0.95,(K-1)*q))),(thc.mean(0)-psi0).tolist()]
# Theorem 8.4(a): calibration transfer, closed form vs Schur of full information
err=0
for _ in range(500):
    n1,n2,q,r=8,6,2,2; X1=rng.normal(size=(n1,q)); Z1=rng.normal(size=(n1,r)); Z2=rng.normal(size=(n2,r))
    S1=np.diag(rng.uniform(0.1,1,n1)); S2=np.diag(rng.uniform(0.1,1,n2)); A1,A2=np.linalg.inv(S1),np.linalg.inv(S2)
    J=np.block([[X1,Z1],[np.zeros((n2,q)),Z2]]); Sinv=np.block([[A1,np.zeros((n1,n2))],[np.zeros((n2,n1)),A2]])
    full=schur(J.T@Sinv@J,q)
    cf=X1.T@A1@X1-X1.T@A1@Z1@np.linalg.inv(Z1.T@A1@Z1+Z2.T@A2@Z2)@Z1.T@A1@X1
    err=max(err,np.max(np.abs(full-cf)))
out['calibration_transfer_closed_form_maxerr']=float(err)
# Theorem 8.4(b): exact records + Route 1 information on the rest
err=0
for _ in range(500):
    p,qr=5,2; C=rng.normal(size=(qr,p)); Nn=np.linalg.svd(C)[2][qr:].T
    G=rng.normal(size=(7,p)); I1=G.T@G
    # constrained CRB via limit of adding strong record information
    big=I1+1e10*C.T@C; Vlim=np.linalg.inv(big); Vcf=Nn@np.linalg.inv(Nn.T@I1@Nn)@Nn.T
    err=max(err,np.max(np.abs(Vlim-Vcf)))
out['records_plus_route1_constrained_bound_maxerr']=float(err)
# Theorem 8.4(c): partial records + cohort prior, Gaussian conditioning
p,qr,n=4,2,300000; M=rng.normal(size=(p,p)); Om=M@M.T+0.1*np.eye(p); mu=rng.normal(size=p); C=rng.normal(size=(qr,p))
m=rng.multivariate_normal(mu,Om,n); v=m@C.T
Kg=Om@C.T@np.linalg.inv(C@Om@C.T); mh=mu+(v-mu@C.T)@Kg.T
Post=Om-Kg@C@Om
out['records_plus_prior_mse_mc_vs_theory']=[float(np.mean(np.sum((m-mh)**2,1))),float(np.trace(Post))]
out['records_plus_prior_post_rank']=int(np.linalg.matrix_rank(Post,tol=1e-8))
# Theorem 8.5: Route 1 alone, misspecified rule: bias and residual noncentrality
n,R=12,100000; X=rng.normal(size=(n,2)); dvec=0.5*X[:,0]+rng.normal(size=n)*0.4; eta,s=0.7,0.2; phi=np.array([1.,2.])
Y=X@phi+eta*dvec+s*rng.normal(size=(R,n)); B=np.linalg.lstsq(X,Y.T,rcond=None)[0].T
Px=X@np.linalg.pinv(X); res=Y-Y@Px.T; rss=np.sum(res**2,1)/s**2
out['route1_alone_bias_mc_vs_theory']=[(B.mean(0)-phi).tolist(),(eta*np.linalg.solve(X.T@X,X.T@dvec)).tolist()]
out['route1_alone_rss_mean_mc_vs_df_plus_lambda']=[float(rss.mean()),float(n-2+eta**2*np.sum(((np.eye(n)-Px)@dvec)**2)/s**2)]
dIn=X@np.array([0.3,-0.2]); Y2=X@phi+eta*dIn+s*rng.normal(size=(R,n)); res2=Y2-Y2@Px.T
out['route1_alone_inspan_misspec_reject_rate']=float(np.mean(np.sum(res2**2,1)/s**2>stats.chi2.ppf(0.95,n-2)))

# Draft 4 additions: invariants in Route 1 (Section 5.6 onward), seed 20261219, from the merged invariant note
from scipy.linalg import expm
rng = np.random.default_rng(20261219)


def flow(B, f, z0, t):
    """z(t) for dz/dt = Bz + f, via the augmented matrix exponential."""
    n = len(z0); M = np.zeros((n + 1, n + 1)); M[:n, :n] = B; M[:n, n] = f
    E = expm(M * t); return E[:n, :n] @ z0 + E[:n, n]


# Theorem 4.1 (linear records): L B = Lam L, L f = j  =>  L z(t) = psi_t(L z0) for every gamma
errs, fails = [], []
for trial in range(500):
    n = int(rng.integers(3, 8)); k = int(rng.integers(1, n))
    L = rng.normal(size=(k, n)); Lp = np.linalg.pinv(L); P = np.eye(n) - Lp @ L
    Lam = rng.normal(size=(k, k)) - 1.5 * np.eye(k); j = rng.normal(size=k); z0 = rng.normal(size=n)
    for g in range(3):
        B = Lp @ Lam @ L + P @ rng.normal(size=(n, n)) - 1.0 * P
        f = Lp @ j + P @ rng.normal(size=n); t = rng.uniform(0.1, 2)
        lhs = L @ flow(B, f, z0, t); rhs = flow(Lam, j, L @ z0, t)
        errs.append(np.max(np.abs(lhs - rhs)) / max(1, np.max(np.abs(rhs))))
    B2 = B + 0.1 * rng.normal(size=(n, n))          # breaks L B = Lam L
    lhs = L @ flow(B2, f, z0, t); fails.append(np.max(np.abs(lhs - rhs)) / max(1, np.max(np.abs(rhs))))
out['inv_thm_linear_record_max_rel_err'] = float(max(errs))
out['inv_thm_linear_broken_median_rel_err'] = float(np.median(fails))

# Corollary 4.3: spec(Lam) inside spec(A') for left-invariant subspaces of a Hurwitz A'
inc = 0
for trial in range(500):
    p = int(rng.integers(2, 7))
    while True:
        A = rng.normal(size=(p, p)) - 2.5 * np.eye(p)
        if np.max(np.linalg.eigvals(A).real) < 0: break
    w, Vl = np.linalg.eig(A.T)
    real = np.where(np.abs(w.imag) < 1e-12)[0]
    if len(real) == 0: inc += 1; continue
    k = 1 + int(rng.integers(0, len(real)))
    L = Vl[:, real[:k]].real.T; Lam = L @ A @ np.linalg.pinv(L)
    ok = np.allclose(L @ A, Lam @ L, atol=1e-9) and all(
        np.min(np.abs(np.linalg.eigvals(A) - e)) < 1e-8 for e in np.linalg.eigvals(Lam))
    inc += ok
out['inv_cor_hurwitz_spectrum_inclusion'] = f'{inc} of 500'

# Theorem 5.1: horizon dichotomy
p, n = 2, 5
S = rng.normal(size=(n, n)); Si = np.linalg.inv(S); G = rng.normal(size=(n, p))
def info(B, t, G=G): E = expm(B * t) @ G; return E.T @ E
Bc = S @ np.diag([0, 0, -0.5, -1, -2]) @ Si; Pi = S @ np.diag([1, 1, 0, 0, 0]) @ Si
Iinf = G.T @ Pi.T @ Pi @ G
out['inv_thm_horizon_conserved_rel_gap_t40'] = float(np.linalg.norm(info(Bc, 40) - Iinf) / np.linalg.norm(Iinf))
out['inv_thm_horizon_limit_rank_equals_rank_L0G'] = bool(np.linalg.matrix_rank(Iinf) == np.linalg.matrix_rank(Si[:2] @ G))
Gperp = S[:, 2:] @ rng.normal(size=(3, p))      # loads only decaying modes: L0 G = 0
out['inv_thm_horizon_unloaded_info_t40'] = float(np.trace(info(Bc, 40, Gperp)))
Bh = S @ np.diag([-0.3, -0.5, -0.7, -1, -2]) @ Si
out['inv_thm_horizon_hurwitz_trace_times_exp(0.6t)'] = {str(t): float(np.trace(info(Bh, t)) * np.exp(0.6 * t)) for t in [10, 20, 40, 80]}

# Proposition 4.4: leaky record bound
ratios = []
for trial in range(1000):
    n = int(rng.integers(3, 7)); l = rng.normal(size=n); Pl = np.eye(n) - np.outer(l, l) / (l @ l)
    eps = 0.05 * rng.normal(size=n)
    B = Pl @ (rng.normal(size=(n, n)) - 2 * np.eye(n)) + np.outer(l, eps) / (l @ l)
    f = Pl @ rng.normal(size=n); z0 = rng.normal(size=n); T = rng.uniform(0.5, 3)
    ts = np.linspace(0, T, 801); Z = np.array([flow(B, f, z0, t) for t in ts])
    integ = np.trapezoid(np.linalg.norm(Z, axis=1), ts)
    ratios.append(abs(l @ Z[-1] - l @ z0) / (np.linalg.norm(eps) * integ))
out['inv_prop_leak_max_ratio_to_bound'] = float(max(ratios))


# Theorem 7.1: element-resolved isochron with a flat post-alteration path
def fit_kink(C, A):
    best = None
    for K in np.linspace(np.min(C), np.max(C), 241)[1:-1]:
        X = np.column_stack([np.ones_like(C), np.minimum(C, K), np.maximum(C - K, 0)])
        coef = np.linalg.lstsq(X, A, rcond=None)[0]; rss = np.sum((X @ coef - A) ** 2)
        if best is None or rss < best[0]: best = (rss, coef)
    return best[1]

def elements(n, Lspan, T, x0, x1, kappa, omega, c, rel_A=0., rel_C=0.):
    u = np.sort(rng.uniform(0, Lspan, n))
    A = c + kappa * (x1 * np.minimum(u, T) + x0 * np.maximum(u - T, 0)); C = omega * u
    return C * (1 + rel_C * rng.normal(size=n)), A * (1 + rel_A * rng.normal(size=n))

e_grid, e_known = [], []
for trial in range(300):
    x0, x1 = rng.uniform(4, 12, 2); T = rng.uniform(20, 80); om = rng.uniform(0.01, 5)
    C, A = elements(24, 120, T, x0, x1, rng.uniform(1e-4, 1e-2), om, rng.uniform(-1, 1))
    coef = fit_kink(C, A); e_grid.append(abs(x1 * coef[2] / coef[1] - x0) / x0)
    X = np.column_stack([np.ones_like(C), np.minimum(C, om * T), np.maximum(C - om * T, 0)])
    coef = np.linalg.lstsq(X, A, rcond=None)[0]; e_known.append(abs(x1 * coef[2] / coef[1] - x0) / x0)
out['inv_thm_elements_noise_free_max_rel_err_known_kink'] = float(max(e_known))
out['inv_thm_elements_noise_free_median_rel_err_grid_kink'] = float(np.median(e_grid))
mc = {}
for T in [20, 40, 60, 80, 100]:
    e = []
    for r in range(400):
        C, A = elements(24, 120, T, 6.0, 9.0, 2e-3, 1.0, 0.0, rel_A=0.01, rel_C=0.01)
        coef = fit_kink(C, A); e.append(abs(9.0 * coef[2] / coef[1] - 6.0) / 6.0)
    mc[str(T)] = float(np.median(e))
out['inv_thm_elements_mc_median_rel_err_by_T_days'] = mc

# Corollary 9.1: stamp-and-calibrate as closure plus shared gain (triangular kernel, L = 120)
Lk = 120.; Kbar = lambda t: (1 - t / Lk) ** 2
x0, x1, tc = 6.0, 9.0, 2.0
errs = []
for trial in range(1000):
    kap = rng.uniform(0.1, 10); a1, b1 = Kbar(tc), x1 * (1 - Kbar(tc)); b2 = x1
    y1, y2 = kap * (a1 * x0 + b1), kap * b2
    errs.append(abs((b2 * y1 / y2 - b1) / a1 - x0))
out['inv_stamp_exact_max_err'] = float(max(errs))
out['inv_stamp_variance_factor_unfrozen_delay_days'] = {
    str(d): float((1 + x1 * (1 - Kbar(tc + d)) / (Kbar(tc + d) * x0)) ** 2) for d in [0, 14, 28, 56, 84]}
bias = {}
for delta in [-1, 1, 2, 5]:
    y1 = Kbar(tc) * x0 + x1 * (1 - Kbar(tc))                  # kappa = 1, y2 = b2
    a1, b1 = Kbar(tc + delta), x1 * (1 - Kbar(tc + delta))    # onset assumed delta days earlier
    bias[str(delta)] = float((y1 - b1) / a1 / x0 - 1)
out['inv_stamp_rel_bias_onset_misspecified_days'] = bias

# Example 9.3: mass balance
errs, kdev, fdev = [], [], []
for trial in range(1000):
    m0 = rng.uniform(1, 10); K = rng.uniform(0.2, 5); z0 = np.array([m0, K * m0])
    k1, k2 = rng.uniform(0.01, 3, 2); j = rng.normal(); t = rng.uniform(0.5, 30)
    B = np.array([[-k1, k2], [k1, -k2]]); z = flow(B, np.array([j, 0.]), z0, t)
    est = (z.sum() - j * t) / (1 + K); errs.append(abs(est - m0) / m0)
    Kh = 1.1 * K; kdev.append(abs((z.sum() - j * t) / (1 + Kh) / m0 - (1 + K) / (1 + Kh)))
    b = rng.normal(); zb = flow(B, np.array([j, b]), z0, t)  # unmeasured flux b into the store
    fdev.append(abs((zb.sum() - j * t) / (1 + K) - m0 - b * t / (1 + K)))
out['inv_mass_balance_max_rel_err'] = float(max(errs))
out['inv_mass_balance_K_misspec_formula_max_dev'] = float(max(kdev))
out['inv_mass_balance_unmeasured_flux_shift_formula_max_dev'] = float(max(fdev))

# Proposition 8.1: invariance across contexts (rank-one alteration directions in R^p)
res = {}
p = 5
for label, offset in [('family_through_reference', False), ('family_with_common_offset', True)]:
    agree, bias_inv = 0, []
    for trial in range(500):
        Gs = [np.outer(rng.normal(size=p), rng.normal(size=p + 1)) for _ in range(2)]
        base = np.outer(rng.normal(size=p), rng.normal(size=p + 1)) if offset else np.zeros((p, p + 1))
        alts = [base + ph[0] * Gs[0] + ph[1] * Gs[1] for ph in rng.normal(size=(4, 2))]
        incs = np.hstack([alts[k] - alts[0] for k in range(1, 4)])
        inv = p - np.linalg.matrix_rank(incs); pres = p - np.linalg.matrix_rank(np.hstack([alts[0], incs]))
        agree += (inv == pres)
    res[label] = f'invariant rows equal preserved rows in {agree} of 500 (invariant dim {inv}, preserved dim {pres} in last draw)'
out['inv_prop_contexts'] = res

# Proposition 7.2: geochronological isochron
errs = []
for trial in range(500):
    lam = rng.uniform(0.01, 1); t = rng.uniform(0.1, 5); r0 = rng.uniform(0.1, 2)
    S_ = rng.uniform(1, 10, 8); P0 = rng.uniform(0, 5, 8) * S_; D0 = r0 * S_
    Pt = P0 * np.exp(-lam * t); Dt = D0 + P0 - Pt
    slope, icpt = np.polyfit(Pt / S_, Dt / S_, 1)
    errs.append(max(abs(icpt - r0) / r0, abs(np.log1p(slope) / lam - t) / t))
out['inv_isochron_max_rel_err_r0_and_t'] = float(max(errs))


json.dump(out,open('checks_paper1.json','w'),indent=1); print(out)
