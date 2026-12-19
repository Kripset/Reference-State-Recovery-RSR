# Numerical check of Theorem 3(b) (half-line gauge), 18 Dec 2026. Seed 20261218.
# Run: python thm3b_check.py   (numpy only)
import numpy as np
rng = np.random.default_rng(20261218)

def build_A(m, g, alpha=1.0, beta=-1.0):
    """Construction from the proof: Am=-g, Ag=alpha m+beta g, Aw_i=-w_i."""
    p = len(m)
    B = np.zeros((p, p)); B[:, 0] = m; B[:, 1] = g
    if p > 2:
        Q, _ = np.linalg.qr(np.column_stack([m, g, rng.standard_normal((p, p-2))]))
        B[:, 2:] = Q[:, 2:]
    M = -np.eye(p)
    M[:2, :2] = np.array([[0.0, alpha], [-1.0, beta]])
    return B @ M @ np.linalg.inv(B)

neg = total = 0; worst = -np.inf; resid = 0
for p in range(2, 7):
    for t in range(2000):
        g = rng.standard_normal(p); m = rng.standard_normal(p)
        a = rng.uniform(0.01, 10); b = -rng.uniform(0.01, 10)
        A = build_A(m, g, a, b)
        worst = max(worst, np.linalg.eigvals(A).real.max())
        resid = max(resid, np.linalg.norm(A @ m + g) / np.linalg.norm(g))
        total += 1; neg += (m @ g < 0)
print("trials", total, "max Re(eig):", worst, "max rel residual:", resid)
print("trials with m.g<0 reached by a Hurwitz A:", neg)

g = np.array([1.0, 0.0]); m = np.array([-1.0, 0.1])
A = build_A(m, g)
print("example m.g =", m @ g, "\nA =\n", A.round(4), "\neig", np.linalg.eigvals(A).round(4),
      "\nAm+g", (A @ m + g).round(12), "\neig of (A+A^T)/2", np.linalg.eigvalsh((A + A.T) / 2).round(4))
c = -0.7; print("ray c<0: forced eigenvalue -1/c =", -1 / c)
for eps in [1e-1, 1e-2, 1e-3]:
    m = np.array([-1.0, eps]); A = build_A(m, g)
    print("eps", eps, "||A||_2", round(np.linalg.norm(A, 2), 2), "max Re eig", np.linalg.eigvals(A).real.max().round(4))
