"""Independent re-derivations for AUDIT_independent_draft8b.md (seed 20261231).
Checks: Thm 5.7(c) sign, Thm 3.1(b), Prop 3.2(c,d), Thm 5.2(c), Thm 5.16 with x1=0,
Cor 5.18 numbers, Prop 7.3 Wedin bound, clock under relative vs additive error,
Thm 5.1 degenerate case G m0 + h = 0."""
import numpy as np
from numpy.linalg import inv, svd, eigvals, norm
from scipy.linalg import expm
rng = np.random.default_rng(20261231)
out = {}
# Thm 5.7(c)
Lam = np.array([[-0.5, 0.2], [0, -0.3]]); t = 3.0
Drho = np.array([[1.0, 0.3], [0.2, 1.5]]); Sig = 0.01*np.eye(2); E = expm(Lam*t)
I_true = (E@Drho).T@inv(Sig)@(E@Drho)
I_paper = Drho.T@expm(-Lam.T*t)@inv(Sig)@expm(-Lam*t)@Drho
m0 = np.array([1., 2.]); N = 200000
r = (E@Drho@m0)[None, :] + rng.multivariate_normal([0, 0], Sig, N)
mhat = (inv(E@Drho)@r.T).T
out['invsuff_c'] = (np.trace(inv(I_true)), np.trace(inv(I_paper)), np.trace(np.cov(mhat.T)))
# Thm 3.1(b) near the excluded half-line
g = np.array([1., 0.]); ok = 0
for eps in [1e-1, 1e-2, 1e-3]:
    m = np.array([-1., eps]); Bm = np.column_stack([m, g]); A = Bm@np.array([[0, 1.], [-1, -1.]])@inv(Bm)
    ok += (max(eigvals(A).real) < 0) and np.allclose(-inv(A)@g, m)
out['gauge_b'] = ok
# Prop 3.2(d)
def rC(A):
    return min(svd(A-1j*w*np.eye(len(A)), compute_uv=False)[-1] for w in np.linspace(-50, 50, 20001))
Ap = np.array([[-1., 20.], [0, -1.2]]); gt = np.array([1., 1.]); rc = rC(Ap); sig = svd(Ap, compute_uv=False)[-1]
rho = 0.9*rc; beta = 0.05; ma = -inv(Ap)@gt; cnt = tot = 0
for _ in range(20000):
    m = ma+rng.normal(size=2)*0.5
    if norm(Ap@m+gt) <= rho*norm(m)+beta:
        tot += 1; r_ = Ap@m+gt; w = rho*norm(m)/(rho*norm(m)+beta)
        D = np.outer(w*r_, m)/(m@m); b = (1-w)*r_; A = Ap-D; gg = gt-b
        cnt += (max(eigvals(A).real) < 0) and np.allclose(-inv(A)@gg, m) and norm(D, 2) <= rho+1e-12
out['norm_d'] = (rc, sig, cnt, tot)
# Thm 5.2(c)
n = 5; a = rng.random(n); ap = rng.random(n); kap = 1.3; x0 = 0.7; s = 0.05
J = np.column_stack([kap*a, x0*a+ap]); Fi = inv(J.T@J/s**2)[0, 0]/x0**2
th = np.arccos(a@ap/norm(a)/norm(ap)); Spre = kap*x0*norm(a); Spost = kap*norm(ap)
out['angle'] = (Fi, s**2/np.sin(th)**2*(1/Spre**2+1/Spost**2+2*np.cos(th)/(Spre*Spost)))
# Thm 5.16 with x1 = 0
T = 30.; u = np.array([5, 10, 15, 40, 60, 80.])
def Ae(par, x1):
    c, k, om, x0 = par; C = om*u; CT = om*T
    return c+k*x1/om*np.minimum(C, CT)+k*x0/om*np.maximum(C-CT, 0)
def jac(f, par, h=1e-6):
    par = np.array(par, float); return np.column_stack([(f(par+h*e)-f(par-h*e))/(2*h) for e in np.eye(len(par))])
for x1 in [2.0, 0.0]:
    Jm = jac(lambda q: Ae(q, x1), [1., 0.8, 0.5, 3.]); Z = Jm[:, :3]; X = Jm[:, 3]
    res = X-Z@np.linalg.lstsq(Z, X, rcond=None)[0]; out[f'elements_x1={x1}'] = float(res@res)
# Cor 5.18
Kb = lambda t, L=120: (1-t/L)**2
out['closure'] = [(1+9*(1-Kb(tt))/(Kb(tt)*6))**2 for tt in [2, 30, 86]]
# Prop 7.3
viol = 0
for _ in range(500):
    p_, k_ = 5, 2; M = rng.normal(size=(p_, p_-k_))@rng.normal(size=(p_-k_, 12)); E_ = 1e-2*rng.normal(size=M.shape)
    U, sv, _ = svd(M); L = U[:, p_-k_:]; Uh, svh, _ = svd(M+E_); Lh = Uh[:, p_-k_:]
    viol += norm((np.eye(p_)-L@L.T)@Lh, 2) > norm(E_, 2)/svh[p_-k_-1]+1e-12
out['wedin_violations'] = int(viol)
# clock: relative vs additive error (lambda=0.1, r0=5, sd 0.02)
out['clock_additive_rel_sd'] = [0.02/np.exp(-0.1*tt)/5 for tt in [0, 10, 50]]
# Prop 3.2(c) edge xi = 1 with A'v orthogonal to g
Ap = np.diag([-1., -2.]); gt = np.array([0., 1.]); ma = -inv(Ap)@gt; v = np.array([1., 0.])
out['norm_c_edge'] = all(norm(Ap@(ma+t_*v)+gt) <= norm(ma+t_*v)+1e-12 for t_ in [0, 1, 10, 1e4])
# Thm 5.1 degenerate case
A = np.array([[-2., 1], [0, -1]]); g = np.array([1., 1.]); m0 = -inv(A)@g
G1 = np.array([[-0.5, 0], [0.3, -0.2]]); h1 = -G1@m0; A1 = A+0.4*G1; g1 = g+0.4*h1; G = 0.6*G1; h = 0.6*h1
out['drift_const'] = [float(norm(-inv(A1-c*G)@(g1-c*h)-m0)) for c in [0.1, 0.5, 2.0]]
for k, v_ in out.items():
    print(k, v_)
