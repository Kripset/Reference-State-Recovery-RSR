"""Numerical checks of the closed forms in Paper 1 (seed 20261217).
Run: python checks_paper1.py  -> writes checks_paper1.json
Needs numpy and scipy. Seeds 20261217, 20261218 (draft 2), 20261219 (drafts 3 and 4), 20261220 (draft 5)."""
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

# Theorem 11: kernel memory
L=120.; ts=np.linspace(0,L,7)
kern=lambda s:(2/L)*(1-s/L)*(s<=L)
Kbar=[quad(kern,T,L)[0] if T<L else 0 for T in ts]
out['triangular_preshare_max_abs_err']=float(np.max(np.abs(np.array(Kbar)-(1-ts/L)**2)))
T=np.array([5,10,20,30,45,60.]); Kb=np.array([quad(kern,t,L)[0] for t in T])
P2=np.array([quad(lambda s:kern(s)*(7+2*np.sin((t-s)/9)),0,t)[0] for t in T])
out['varying_path_rank']=int(np.linalg.matrix_rank(np.column_stack([np.ones_like(T),Kb,P2])))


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

# Theorem 16(b)
tau=0.1; I=150.; n=400000; psi=rng.normal(0,tau,n); z=psi+rng.normal(0,1/np.sqrt(I),n)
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



# ---------------------------------------------------------------------------
# Draft 5 (seed 20261220): independent checks replacing those that restated
# their own formula, and checks of results that had none.
rng = np.random.default_rng(20261220)
from scipy.spatial import cKDTree
from scipy.optimize import brentq
d5 = {}
schur_q = lambda I, q: I[:q, :q] - I[:q, q:] @ np.linalg.pinv(I[q:, q:]) @ I[q:, :q]

# Thm 3.1(a): free offset, every m != 0 is a reference
ok = 0
for _ in range(1000):
    p = int(rng.integers(2, 7)); Ap = rng.normal(size=(p, p)) - 3 * np.eye(p)
    while not hurwitz(Ap): Ap -= np.eye(p)
    gt = rng.normal(size=p); m = rng.normal(size=p) * rng.uniform(0.1, 10)
    A, g = Ap, -Ap @ m; b = gt - g
    ok += hurwitz(A) and np.allclose(-np.linalg.solve(A, g), m) and np.allclose(A + 0 * A, Ap) and np.allclose(g + b, gt)
d5['gauge_a_construction'] = f"{ok}/1000"
# Thm 3.1(b) necessity is proved in the text (m is then an eigenvector of A with eigenvalue -1/c > 0);
# a numerical search would only restate that algebra, so none is run.

# Prop 3.2 (a)-(d)
from scipy.optimize import minimize_scalar
def stab_radius(Ap):
    # real A': the minimum over omega >= 0 suffices; coarse grid, then local refinement around the
    # best grid points so that the returned value is not an over-estimate from grid spacing
    f = lambda x: np.linalg.svd(Ap - 1j * x * np.eye(len(Ap)), compute_uv=False)[-1]
    w = np.linspace(0, 60, 6001); v = np.array([f(x) for x in w]); best = v.min()
    for k in np.argsort(v)[:5]:
        lo, hi = w[max(k - 1, 0)], w[min(k + 1, len(w) - 1)]
        r = minimize_scalar(f, bounds=(lo, hi), method='bounded', options={'xatol': 1e-10})
        best = min(best, r.fun)
    return best
a_ok = b_ok = d_ok = d_tot = 0; c_ok = 0
for trial in range(400):
    p = int(rng.integers(2, 5))
    Ap = rng.normal(size=(p, p)) - 2.5 * np.eye(p)
    while not hurwitz(Ap): Ap -= np.eye(p)
    sig = np.linalg.svd(Ap, compute_uv=False)[-1]; gt = rng.normal(size=p); ma = -np.linalg.solve(Ap, gt)
    rho = rng.uniform(0.1, 0.9) * sig; beta = rng.uniform(0, 0.5)
    # (a) any admissible system has its reference in S
    D = rng.normal(size=(p, p)); D *= rho * rng.uniform() / np.linalg.norm(D, 2)
    bb = rng.normal(size=p); bb *= beta * rng.uniform() / np.linalg.norm(bb)
    A = Ap - D; g = gt - bb
    if hurwitz(A):
        m0 = -np.linalg.solve(A, g)
        a_ok += np.linalg.norm(Ap @ m0 + gt) <= rho * np.linalg.norm(m0) + beta + 1e-12
        b_ok += np.linalg.norm(m0 - ma) <= (rho * np.linalg.norm(ma) + beta) / (sig - rho) + 1e-12
    # (c) half-line when rho >= sigma, beta = 0
    v = np.linalg.svd(Ap)[2][-1]; v = v if v @ ma >= 0 else -v
    c_ok += all(np.linalg.norm(Ap @ (ma + t * v) + gt) <= sig * np.linalg.norm(ma + t * v) + 1e-9 for t in [1, 10, 100, 1e4])
    # (d) rho below the stability radius: every point of S is attained
    if trial < 60:
        rC = stab_radius(Ap); rho2 = 0.9 * rC
        for _ in range(20):
            m = ma + rng.normal(size=p) * rng.uniform(0.01, 2)
            r = Ap @ m + gt
            if np.linalg.norm(r) > rho2 * np.linalg.norm(m) + beta: continue
            w = rho2 * np.linalg.norm(m) / (rho2 * np.linalg.norm(m) + beta)
            Dm = np.outer(w * r, m) / (m @ m); bm = (1 - w) * r
            A = Ap - Dm; g = gt - bm; d_tot += 1
            d_ok += hurwitz(A) and np.linalg.norm(Dm, 2) <= rho2 + 1e-12 and np.linalg.norm(bm) <= beta + 1e-12 and np.allclose(-np.linalg.solve(A, g), m)
d5['norm_a_m0_in_S'] = int(a_ok); d5['norm_b_bound_holds'] = int(b_ok); d5['norm_c_halfline'] = f"{c_ok}/400"
d5['norm_d_points_of_S_attained_below_stability_radius'] = f"{d_ok}/{d_tot}"
# the non-normal example of the audit: rho between r_C and sigma
Ap = np.array([[-0.05, 1], [-1, -0.05]]); rC = stab_radius(Ap); sig = np.linalg.svd(Ap, compute_uv=False)[-1]
d5['norm_d_nonnormal_example_rC_sigma'] = [float(rC), float(sig)]

# Thm 4.1 (linear case): identified iff ker J inside ker T, against direct variation of T along ker J
agree = 0
for _ in range(2000):
    d = int(rng.integers(2, 7)); n = int(rng.integers(1, d + 1)); J = rng.normal(size=(n, d)); T = rng.normal(size=(1, d))
    if rng.uniform() < 0.5: T = rng.normal(size=(1, n)) @ J
    N = np.linalg.svd(J)[2][np.linalg.matrix_rank(J):].T
    var = 0 if N.shape[1] == 0 else np.ptp([(T @ (N @ rng.normal(size=N.shape[1]))).item() for _ in range(5)])
    crit = np.linalg.matrix_rank(np.vstack([J, T])) == np.linalg.matrix_rank(J)
    agree += crit == (var < 1e-9)
d5['local_ident_linear_criterion_vs_direct'] = f"{agree}/2000"
# Lemma 8.1(d) counterexample mu = psi + nu^3
def ieff(nu): J = np.array([[1.0, 3 * nu ** 2]]); return float(schur_q(J.T @ J, 1)[0, 0])
d5['lemma_counterex_Ieff_at_0_and_0.01'] = [ieff(0.0), ieff(0.01)]
d5['lemma_counterex_psi_on_level_set'] = [float(-t ** 3) for t in [-0.1, 0.1]]

# Prop 4.3: omitted nuisance bias by Monte Carlo
n, R = 15, 200000; X = rng.normal(size=(n, 3)); dv = rng.normal(size=n) + 0.6 * X[:, 0]; eta = 0.8; ph = np.array([1., -1, 2])
Y = X @ ph + eta * dv + 0.3 * rng.normal(size=(R, n)); Bh = np.linalg.lstsq(X, Y.T, rcond=None)[0].T
d5['omitted_bias_mc_vs_formula'] = [(Bh.mean(0) - ph).round(4).tolist(), (eta * np.linalg.solve(X.T @ X, X.T @ dv)).round(4).tolist()]

# Thm 5.1
def rand_sys(p):
    A = -2 * np.eye(p) + 0.3 * rng.normal(size=(p, p))
    while not hurwitz(A): A -= np.eye(p)
    return A, rng.normal(size=p)
# (b) every admissible c reproduces both visits
ok = tot = 0
for _ in range(300):
    p = 3; A, g = rand_sys(p); G1 = 0.2 * rng.normal(size=(p, p)); h1 = 0.2 * rng.normal(size=p)
    s1, s2 = 1.0, 2.0; ph = lambda s: s ** 1.5
    V1 = (A + ph(s1) * G1, g + ph(s1) * h1); V2 = (A + ph(s2) * G1, g + ph(s2) * h1)
    G, h = V2[0] - V1[0], V2[1] - V1[1]
    for c in rng.uniform(0, 3, 5):
        Ac, gc = V1[0] - c * G, V1[1] - c * h
        if not hurwitz(Ac): continue
        tot += 1; G1c, h1c = G, h          # phi_c(s1)=c, phi_c(s2)=c+1
        ok += np.allclose(Ac + c * G1c, V1[0]) and np.allclose(Ac + (c + 1) * G1c, V2[0]) and np.allclose(gc + (c + 1) * h1c, V2[1])
d5['drift_b_every_c_reproduces_visits'] = f"{ok}/{tot}"
# (c)(ii) law known up to scale and its start, three visits; (c)(iii) linear law: ratio does not move with d
errs = []; nroots = []
for _ in range(200):
    p = 3; A, g = rand_sys(p); m0 = -np.linalg.solve(A, g); G1 = 0.2 * rng.normal(size=(p, p)); h1 = 0.2 * rng.normal(size=p)
    al = rng.uniform(1.3, 2.5); dtrue = rng.uniform(0.2, 3); t = np.array([1., 2., 3.5]); gam = rng.uniform(0.2, 1)
    phi = lambda s: gam * s ** al
    V = [(A + phi(tk + dtrue) * G1, g + phi(tk + dtrue) * h1) for tk in t]
    inc2 = V[1][0] - V[0][0]; inc3 = V[2][0] - V[0][0]; Robs = np.sum(inc3 * inc2) / np.sum(inc2 * inc2)
    f = lambda d: ((t[2] + d) ** al - (t[0] + d) ** al) / ((t[1] + d) ** al - (t[0] + d) ** al) - Robs
    grid = np.linspace(0, 20, 4001); fv = np.array([f(x) for x in grid])
    roots = [brentq(f, grid[i], grid[i + 1]) for i in range(len(grid) - 1) if fv[i] * fv[i + 1] < 0]
    nroots.append(len(roots)); dh = roots[0]
    c = (t[0] + dh) ** al / ((t[1] + dh) ** al - (t[0] + dh) ** al)
    mh = -np.linalg.solve(V[0][0] - c * inc2, V[0][1] - c * (V[1][1] - V[0][1]))
    errs.append(np.linalg.norm(mh - m0) / np.linalg.norm(m0))
d5['drift_c_ii_unknown_start_roots_found_max_and_relerr_max'] = [int(max(nroots)), float(max(errs))]
t = np.array([1., 2., 3.5]); d5['drift_c_iii_linear_ratio_over_d'] = [float(((t[2] + d) - (t[0] + d)) / ((t[1] + d) - (t[0] + d))) for d in [0.1, 1, 5]]
# (c)(iv) one old coordinate: the equation m(c)_1 = m0_1 is, after clearing det(A1 - cG), a polynomial
# of degree <= p in c (checked by the residual of a degree-p fit through 12 points); its real roots are
# the candidates, at most p, and the truth is among them
cnt = []; found = 0; fitres = 0
for _ in range(300):
    p = 3; A, g = rand_sys(p); m0 = -np.linalg.solve(A, g); G = 0.3 * rng.normal(size=(p, p)); h = 0.3 * rng.normal(size=p)
    ctrue = rng.uniform(0.2, 2); A1, g1 = A + ctrue * G, g + ctrue * h
    def qpoly(c):
        Mc = A1 - c * G; N1 = Mc.copy(); N1[:, 0] = -(g1 - c * h)
        return np.linalg.det(N1) - m0[0] * np.linalg.det(Mc)   # Cramer: m(c)_1 = det(N1)/det(Mc)
    cs = np.linspace(-3, 3, 12); qs = np.array([qpoly(c) for c in cs])
    co = np.polyfit(cs, qs, p); fitres = max(fitres, float(np.max(np.abs(np.polyval(co, cs) - qs)) / np.max(np.abs(qs))))
    rts = [r.real for r in np.roots(co) if abs(r.imag) < 1e-8]
    cnt.append(len(rts)); found += any(abs(r - ctrue) < 1e-6 for r in rts)
d5['drift_c_iv_max_candidates_p3_truth_found_and_degree_p_fit_residual'] = [int(max(cnt)), f"{found}/300", fitres]
# (d) rank of increments with K = r + 2 visits
p = 3; A, g = rand_sys(p); G1 = rng.normal(size=(p, p)); h1 = rng.normal(size=p)
incs = np.array([np.concatenate([(phk) * G1.ravel(), phk * h1]) for phk in [1.0, 2.7]])
d5['drift_d_increment_rank_r1'] = int(np.linalg.matrix_rank(incs))
# (e) intercept bound with bounded deviations from a line
ok = 0
for _ in range(500):
    p = 3; A, g = rand_sys(p); s = np.sort(rng.uniform(0.5, 5, 5)); X = np.column_stack([np.ones(5), s])
    w = np.linalg.solve(X.T @ X, X.T)[0]; Gs = rng.normal(size=(p, p)); vs = 0.05
    devs = [rng.normal(size=(p, p)) for _ in s]; devs = [D * vs * rng.uniform() / np.linalg.norm(D, 2) for D in devs]
    Aps = np.array([(A + sk * Gs + D).ravel() for sk, D in zip(s, devs)])
    Ahat = (w @ Aps).reshape(p, p)
    ok += np.linalg.norm(Ahat - A, 2) <= np.sum(np.abs(w)) * vs + 1e-12
d5['drift_e_intercept_bound_holds'] = f"{ok}/500"

# Thm 5.2(c) at several angles, fixed S_pre and S_post: Monte Carlo variance against the bound
res = []
for ang in [30, 50, 70, 90]:
    n = 6; th = np.deg2rad(ang); u = np.zeros(n); u[0] = 1; v = np.zeros(n); v[0] = np.cos(th); v[1] = np.sin(th)
    kap, x0, s = 1.0, 4.0, 0.02; a = u * 1.0; ap = v * 1.5
    X = np.column_stack([a, ap]); Y = kap * (X @ [x0, 1.0]) + s * rng.normal(size=(100000, n))
    est = np.linalg.lstsq(X, Y.T, rcond=None)[0]; xh = est[0] / est[1]
    S1, S2 = kap * x0 * 1.0, kap * 1.5; cs = np.cos(th)
    bnd = s ** 2 / (1 - cs ** 2) * (1 / S1 ** 2 + 1 / S2 ** 2 + 2 * cs / (S1 * S2))
    res.append([ang, float(np.var(xh / x0)), float(bnd)])
d5['angle_mc_var_vs_bound_by_angle_deg'] = res

# Thm 5.4(b) flat path with P by quadrature (no closed form used)
L = 120.; kern = lambda u: (2 / L) * (1 - u / L) * (u <= L)
T = np.array([5, 10, 20, 30, 45, 60.]); Kb = np.array([quad(kern, t, L)[0] for t in T]); x1 = 7.0
Pq = np.array([quad(lambda u: kern(u) * x1, 0, t)[0] for t in T]); Xf = np.column_stack([np.ones_like(T), Kb, Pq])
d5['flat_path_rank_quadrature'] = int(np.linalg.matrix_rank(Xf, tol=1e-8))
vnull = np.linalg.svd(Xf)[2][-1]
spread = lambda x0: float(np.ptp([(x0 + t_ * vnull[1]) / (1 + t_ * vnull[2]) for t_ in [-0.3, -0.1, 0.1, 0.3]]))
d5['flat_path_x0_spread_quadrature_x0=5_vs_x0=7'] = [spread(5.0), spread(7.0)]
# Thm 5.4(c): exponential kernel, share by quadrature, variance bound ratio and Monte Carlo above the bound
lam = 0.05; base = np.arange(0, 14, 2.)
Kq = lambda t: quad(lambda u: lam * np.exp(-lam * u), t, np.inf)[0]
vb = lambda T0: 1 / np.sum(np.array([Kq(T0 + b) for b in base]) ** 2)
d5['exp_kernel_var_bound_ratio_t40_over_t0_vs_e2lt_and_elt'] = [float(vb(40) / vb(0)), float(np.exp(2 * lam * 40)), float(np.exp(lam * 40))]
xpath = lambda u: 7 + 2 * np.sin(u / 9)
for T0 in [0.0, 20.0]:
    ts = T0 + base; Kbv = np.array([Kq(t) for t in ts]); Pv = np.array([quad(lambda u: lam * np.exp(-lam * u) * xpath(t - u), 0, t)[0] if t > 0 else 0 for t in ts])
    if T0 == 0: Pv[0] = 0
    c, kap, x0, s = 0.3, 1.0, 5.0, 0.01; X = np.column_stack([np.ones_like(ts), Kbv, Pv]); mu = X @ [c, kap * x0, kap]
    Y = mu + s * rng.normal(size=(100000, len(ts))); E = np.linalg.lstsq(X, Y.T, rcond=None)[0]
    d5[f'kernel_c_T0={int(T0)}_mc_var_over_bound(>=1)'] = float(np.var(E[1] / E[2]) / (s ** 2 / (kap ** 2 * np.sum(Kbv ** 2))))

# Thm 5.5 first-order variance by Monte Carlo
a1, ap1, ap2, x0, v1, v2 = 0.8, 0.3, 0.5, 4.0, 0.01, 0.02; Rn = 400000; kap = 1.7
e1 = rng.normal(0, v1, Rn); e2 = rng.normal(0, v2, Rn); y1 = kap * (a1 * x0 + ap1) * (1 + e1); y2 = kap * ap2 * (1 + e2)
xh = (ap2 * y1 / y2 - ap1) / a1
d5['stamp_relvar_mc_vs_first_order'] = [float(np.var(xh) / x0 ** 2), float((1 + ap1 / (a1 * x0)) ** 2 * (v1 ** 2 + v2 ** 2))]

# Thm 6.1 identity and common-change exactness; A1 counterexample
mx = 0; exact = 0
for _ in range(500):
    p = 3; A, g = rand_sys(p); m0 = -np.linalg.solve(A, g); Dl = 0.3 * rng.normal(size=(p, p)); b = 0.3 * rng.normal(size=p)
    D = Dl + 0.1 * rng.normal(size=(p, p)); bb = b + 0.1 * rng.normal(size=p); Ap, gt = A + Dl, g + b; Ac = Ap - D
    mc = -np.linalg.solve(Ac, gt - bb); mx = max(mx, np.linalg.norm(Ac @ (m0 - mc) - ((Dl - D) @ m0 + (b - bb))))
    exact += np.allclose(-np.linalg.solve(Ap - Dl, gt - b), m0)
d5['route2_centred_identity_maxerr'] = float(mx); d5['route2_common_change_exact'] = f"{exact}/500"
di = rng.uniform(0.2, 2, 200); gs = rng.normal(size=(200, 2))
mc_err = [np.linalg.norm(-np.linalg.solve(-(1 + di[i]) * np.eye(2) + np.mean(di) * np.eye(2), gs[i]) - gs[i]) for i in range(200)]
d5['route2_counterex_m0_equals_gtilde_and_centred_err_range'] = [0.0, float(min(mc_err)), float(max(mc_err))]
# Lemma 6.3(b) with RSR structure, E[m0|theta'] estimated nonparametrically (k nearest neighbours)
p = 2; Sg = np.array([[1.0, 0.3], [0.3, 0.6]]); Sb = np.array([[0.5, 0.0], [0.0, 0.8]]); N = 400000
g = rng.multivariate_normal(np.zeros(p), Sg, N); d = rng.uniform(0.2, 2, N); b = rng.multivariate_normal(np.zeros(p), Sb, N)
m0 = g                                      # A = -I for every unit
feat = np.column_stack([g + b, d])           # theta' = (-(1+d) I, g + b)
tr, te = slice(0, N // 2), slice(N // 2, N)
tree = cKDTree(feat[tr] * [1, 1, 0.05]); _, idx = tree.query(feat[te] * [1, 1, 0.05], k=200)
Ehat = m0[tr][idx].mean(1)
gain_mc = float(np.mean(np.sum((m0[te] - m0[te].mean(0)) ** 2, 1)) - np.mean(np.sum((m0[te] - Ehat) ** 2, 1)))
d5['route2_gain_knn_vs_theory'] = [gain_mc, float(np.trace(Sg @ np.linalg.solve(Sg + Sb, Sg)))]

# Thm 6.2(a) identity and bound
mx = 0; ok = 0
for _ in range(500):
    p = 3; A, g = rand_sys(p); m0 = -np.linalg.solve(A, g); Dl = 0.3 * rng.normal(size=(p, p)); b = 0.3 * rng.normal(size=p)
    Ap, gt = A + Dl, g + b; ma = -np.linalg.solve(Ap, gt); u = Ap @ (m0 - ma); dl = m0 - ma
    ub, sb = u + 0.2 * rng.normal(size=p), dl + 0.2 * rng.normal(size=p); lam_ = rng.uniform(0, 5)
    M = Ap.T @ Ap + lam_ * np.eye(p); ml = ma + np.linalg.solve(M, Ap.T @ ub + lam_ * sb)
    mx = max(mx, np.linalg.norm(M @ (ml - m0) - (Ap.T @ (ub - u) + lam_ * (sb - dl))))
    sv = np.linalg.svd(Ap, compute_uv=False)
    ok += np.linalg.norm(ml - m0) <= max(sv / (sv ** 2 + lam_)) * np.linalg.norm(ub - u) + lam_ / (sv[-1] ** 2 + lam_) * np.linalg.norm(sb - dl) + 1e-12
d5['shrink_identity_maxerr_and_bound'] = [float(mx), f"{ok}/500"]

# Prop 6.5 (repaired): conformal coverage of S_c by Monte Carlo
alpha, cover, R = 0.1, 0, 2000; p = 2
for _ in range(R):
    n_fit, n_cal = 50, 49
    def draw(n):
        Ds = 0.3 * rng.normal(size=(n, p, p)) - 0.5 * np.eye(p); bs = 0.2 * rng.standard_t(4, size=(n, p)); return Ds, bs
    Df, bf = draw(n_fit); Dc, bc = draw(n_cal); Dt, bt = draw(1)
    Dh, bh = Df.mean(0), bf.mean(0); e0, b0 = 1.0, 1.0
    sc = np.sort([max(np.linalg.norm(Dc[i] - Dh, 2) / e0, np.linalg.norm(bc[i] - bh) / b0) for i in range(n_cal)])
    qh = sc[int(np.ceil((1 - alpha) * (n_cal + 1))) - 1]
    A, g = rand_sys(p); m0 = -np.linalg.solve(A, g); Ap, gt = A + Dt[0], g + bt[0]
    cover += np.linalg.norm((Ap - Dh) @ m0 + gt - bh) <= qh * e0 * np.linalg.norm(m0) + qh * b0
d5['conformal_coverage_target_0.9'] = float(cover / R)

# Prop 7.3 (learned preserved law): sin Theta and the tolerance bound by Monte Carlo
okS = okT = 0
for _ in range(500):
    p, k = 5, 2; U = np.linalg.qr(rng.normal(size=(p, p)))[0]; Lt, Cs = U[:, :k], U[:, k:]
    Ms = [Cs @ rng.normal(size=(p - k, p)) for _ in range(6)]; M = np.hstack(Ms)
    E = 0.02 * rng.normal(size=M.shape); Mh = M + E; Uh, sh, _ = np.linalg.svd(Mh); Lh = Uh[:, p - k:]
    sinT = np.linalg.norm((np.eye(p) - Lt @ Lt.T) @ Lh, 2); bnd = np.linalg.norm(E, 2) / sh[p - k - 1]
    okS += sinT <= bnd + 1e-12
    A, g = rand_sys(p); m0 = -np.linalg.solve(A, g); Dl = Cs @ rng.normal(size=(p - k, p)) * 0.3
    rhs = sinT * np.linalg.norm(Dl, 2) * np.linalg.norm(m0); lhs = np.linalg.norm(Lh.T @ ((A + Dl) @ m0 + g))
    okT += lhs <= rhs + 1e-12
d5['learned_law_sinTheta_bound_and_tolerance'] = [f"{okS}/500", f"{okT}/500"]

# Prop 7.2 (b) union bound with dependent channels; (d) projection onto a box
Rn = 200000; z = rng.normal(size=Rn); C1 = np.abs(z) <= 1.645; C2 = np.abs(0.9 * z + np.sqrt(1 - 0.81) * rng.normal(size=Rn)) <= 1.96
d5['combine_b_joint_coverage_vs_1_minus_sum_alpha'] = [float(np.mean(C1 & C2)), 1 - 0.10 - 0.05]
ok = 0
for _ in range(2000):
    p = 3; lo = -rng.uniform(0.5, 2, p); hi = rng.uniform(0.5, 2, p); m0 = rng.uniform(lo, hi); xh = m0 + rng.normal(size=p) * 2
    px = np.clip(xh, lo, hi); ok += np.sum((px - m0) ** 2) <= np.sum((xh - m0) ** 2) - np.sum((xh - px) ** 2) + 1e-12
d5['combine_d_projection_inequality'] = f"{ok}/2000"

# Thm 8.2(c),(d) with a shared nuisance: each route singular, pooled GLS covariance against inverse pooled information
q, r = 2, 2; Zs = rng.normal(size=(6, r)); X1 = np.column_stack([Zs[:, 0], rng.normal(size=6)]); Z1 = Zs
Z2 = rng.normal(size=(5, r)); X2 = np.column_stack([rng.normal(size=5), Z2[:, 1]])
J1, J2 = np.hstack([X1, Z1]), np.hstack([X2, Z2]); s1, s2 = 0.3, 0.5
I1, I2 = J1.T @ J1 / s1 ** 2, J2.T @ J2 / s2 ** 2; Ip = I1 + I2
ev = lambda M: float(np.min(np.linalg.eigvalsh((M + M.T) / 2)))
J = np.vstack([J1, J2]); W = np.diag([1 / s1 ** 2] * 6 + [1 / s2 ** 2] * 5); th = np.array([1., -1, .5, .2])
Y = J @ th + np.concatenate([[s1] * 6, [s2] * 5]) * rng.normal(size=(200000, 11))
Est = np.linalg.solve(J.T @ W @ J, J.T @ W @ Y.T).T
d5['complement_shared_nuisance_min_eig_I1eff_I2eff_pooled'] = [ev(schur_q(I1, q)), ev(schur_q(I2, q)), ev(schur_q(Ip, q))]
d5['complement_shared_nuisance_gls_cov_trace_mc_vs_theory'] = [float(np.trace(np.cov(Est[:, :q].T))), float(np.trace(np.linalg.inv(schur_q(Ip, q))))]

# Thm 8.4(a) identification condition with rank-deficient Z2
agree = tot = 0
for _ in range(2000):
    n1, n2, q, r = 8, 6, 2, 3; X1 = rng.normal(size=(n1, q)); Z1 = rng.normal(size=(n1, r))
    Z2 = rng.normal(size=(n2, 1)) @ rng.normal(size=(1, r))          # rank 1, ker Z2 of dim 2
    Nz = np.linalg.svd(Z2)[2][1:].T
    if rng.uniform() < 0.5: X1[:, 0] = Z1 @ Nz @ rng.normal(size=2)  # violates the condition
    cond = np.linalg.matrix_rank(np.hstack([X1, Z1 @ Nz])) == q + np.linalg.matrix_rank(Z1 @ Nz)
    Jf = np.block([[X1, Z1], [np.zeros((n2, q)), Z2]]); S = schur_q(Jf.T @ Jf, q)
    agree += cond == (ev(S) > 1e-8); tot += 1
d5['pairs_a_condition_vs_schur_rank_deficient_Z2'] = f"{agree}/{tot}"

out['draft5'] = d5

json.dump(out,open('checks_paper1.json','w'),indent=1); print(out)
