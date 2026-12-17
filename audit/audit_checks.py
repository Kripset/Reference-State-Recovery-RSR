"""Independent re-derivations for the Paper 1 audit (17 Dec 2026). Needs numpy, scipy."""
import numpy as np, itertools
from scipy.optimize import brentq, minimize
rng=np.random.default_rng(7)
out={}
hur=lambda A: np.max(np.linalg.eigvals(A).real)
# 1. Norm-class set: is every point of S the reference of a HURWITZ system with ||A'-A||<=rho?
eps,k=0.05,1.0
Ap=np.array([[-eps,k],[-k,-eps]]); sig=np.linalg.svd(Ap,compute_uv=False)[-1]
rho=0.5; ma=np.array([1.,0.]); gt=-Ap@ma
def best_stab(m):
    r=Ap@m+gt; nm=m/np.linalg.norm(m); n=np.array([-nm[1],nm[0]])
    best=np.inf
    for w1 in np.linspace(-1,1,41):
        for w2 in np.linspace(-1,1,41):
            D=np.outer(r,m)/(m@m)+np.outer([w1,w2],n)
            if np.linalg.norm(D,2)<=rho+1e-12:
                best=min(best,hur(Ap-D))
    return best
bad=0;tot=0;worst=None
for _ in range(400):
    m=ma+rng.uniform(-1.5,1.5,2)
    if np.linalg.norm(Ap@m+gt)<=rho*np.linalg.norm(m):
        tot+=1; b=best_stab(m)
        if b>=0: bad+=1; worst=(m,b)
out['norm_set_points_tested']=tot; out['norm_set_points_with_no_hurwitz_A_on_grid']=bad
out['sigma_min_Aprime']=sig; out['example_bad_point']=None if worst is None else [worst[0].round(3).tolist(),round(worst[1],4)]
# 2. Relative diameter of exact ellipsoid vs 2xi/(1-xi^2), anisotropic A'
viol=0;mx=0
for _ in range(2000):
    p=2; A=rng.normal(size=(p,p)); s=np.linalg.svd(A,compute_uv=False); sg=s[-1]
    xi=rng.uniform(0.05,0.9); rh=xi*sg; g=rng.normal(size=p); m_a=-np.linalg.solve(A,g)
    Q=A.T@A-rh**2*np.eye(p); q=A.T@g; c=g@g
    ctr=-np.linalg.solve(Q,q); R2=ctr@Q@ctr-c
    diam=2*np.sqrt(R2/np.linalg.eigvalsh(Q)[0])
    ratio=diam/np.linalg.norm(m_a)/(2*xi/(1-xi**2)); mx=max(mx,ratio); viol+=ratio>1+1e-9
out['ellipsoid_reldiam_exceeds_2xi_over_1mxi2']=f"{viol}/2000"; out['max_ratio_to_claimed']=mx
# 3. Drift: known growth law (s+d)^alpha with UNKNOWN start d, 3 visits -> d and m0 identified?
p=3; A=-2*np.eye(p)+0.3*rng.normal(size=(p,p)); g=rng.normal(size=p); m0=-np.linalg.solve(A,g)
G=0.2*rng.normal(size=(p,p)); h=0.2*rng.normal(size=p); al=1.5; d=0.7
sv=np.array([1.,2.,3.]); phi=lambda s:(s+d)**al
Aps=[A+phi(s)*G for s in sv]; gps=[g+phi(s)*h for s in sv]
inc2=Aps[1]-Aps[0]; inc3=Aps[2]-Aps[0]
Robs=np.sum(inc3*inc2)/np.sum(inc2*inc2)
f=lambda dd: ((sv[2]+dd)**al-(sv[0]+dd)**al)/((sv[1]+dd)**al-(sv[0]+dd)**al)-Robs
dgrid=np.linspace(0,20,2001); fv=[f(x) for x in dgrid]
roots=[brentq(f,dgrid[i],dgrid[i+1]) for i in range(len(dgrid)-1) if fv[i]*fv[i+1]<0]
dh=roots[0]; c=(sv[0]+dh)**al/((sv[1]+dh)**al-(sv[0]+dh)**al)
mh=-np.linalg.solve(Aps[0]-c*inc2,gps[0]-c*(gps[1]-gps[0]))
out['drift_unknown_start_roots']=roots; out['drift_unknown_start_m0_relerr']=float(np.linalg.norm(mh-m0)/np.linalg.norm(m0))
# 4. Route 2: change not common but m0 a function of theta'
d_i=rng.uniform(0.2,2,5); gs=rng.normal(size=(5,2))
errs=[np.linalg.norm(gs[i]-(-np.linalg.solve(-np.eye(2),gs[i])) ) for i in range(5)]  # m0=-A^{-1}g with A=-I -> g = gtilde
D=-np.mean(d_i)*np.eye(2)
mc_err=[np.linalg.norm(-np.linalg.solve(-(1+d_i[i])*np.eye(2)-D,gs[i])-gs[i]) for i in range(5)]
out['route2_counterex_m0_equals_gtilde_err']=max(errs); out['route2_cohort_centred_err_range']=[min(mc_err),max(mc_err)]
# 5. Lemma 8.1 sentence: mu=psi+nu^3, constant rank, Ieff>0 at 0, psi not locally identified
J0=np.array([[1.,0.]]); Ieff=1.0  # J_nu=0 at nu=0
Zpts=[(-t**3,t) for t in [-0.1,-0.05,0.05,0.1]]
out['lemma_counterex_psi_along_level_set']=[z[0] for z in Zpts]
# 6. Angle law re-derived in (kappa,x0) by finite-difference Fisher info
mx_rel=0
for _ in range(200):
    n=6; a=np.abs(rng.normal(size=n)); b=np.abs(rng.normal(size=n)); kap,x0,s=rng.uniform(0.5,2),rng.uniform(1,5),0.1
    mu=lambda th: th[0]*(a*th[1]+b); th=np.array([kap,x0]); e=1e-6
    J=np.column_stack([(mu(th+e*np.eye(2)[i])-mu(th-e*np.eye(2)[i]))/(2*e) for i in range(2)])
    crb=np.linalg.inv(J.T@J/s**2)[1,1]/x0**2
    ct=a@b/np.linalg.norm(a)/np.linalg.norm(b); S1=kap*x0*np.linalg.norm(a); S2=kap*np.linalg.norm(b)
    paper=s**2/(1-ct**2)*(1/S1**2+1/S2**2+2*ct/(S1*S2))
    mx_rel=max(mx_rel,abs(crb/paper-1))
out['angle_law_indep_fd_max_relerr']=mx_rel
# 7. Exponential kernel: variance bound vs e^{2 lam t}
lam=0.05; base=np.arange(0,14,2.)
vb=lambda T0: 1/np.sum(np.exp(-2*lam*(T0+base)))
out['exp_var_bound_ratio_t40_over_t0']=vb(40)/vb(0); out['e^{lam*40}']=np.exp(lam*40); out['e^{2lam*40}']=np.exp(2*lam*40)
# 8. Pairs(b) when I1 itself singular but ker C ∩ ker I1 = {0}
mxd=0
for _ in range(300):
    p,r=5,2; C=rng.normal(size=(r,p)); N=np.linalg.svd(C)[2][r:].T
    G=rng.normal(size=(p-r,p)); I1=G.T@G   # rank p-r, singular
    Vcf=N@np.linalg.inv(N.T@I1@N)@N.T
    Vlim=np.linalg.inv(I1+1e8*C.T@C); mxd=max(mxd,np.max(np.abs(Vlim-Vcf))/np.max(np.abs(Vcf)))
out['pairs_b_singular_I1_relerr']=mxd
# 9. Stamp: first-order variance formula by MC
a1,b1,b2,x0,v1,v2=0.8,0.3,0.5,4.0,0.01,0.02; R=400000
e1=rng.normal(0,v1,R); e2=rng.normal(0,v2,R); kap=1.7
y1=kap*(a1*x0+b1)*(1+e1); y2=kap*b2*(1+e2); xh=(b2*y1/y2-b1)/a1
out['stamp_var_mc_vs_formula']=[float(np.var(xh)/x0**2),(1+b1/(a1*x0))**2*(v1**2+v2**2)]
out

print(out)
