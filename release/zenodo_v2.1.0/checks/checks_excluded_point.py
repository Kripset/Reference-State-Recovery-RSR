"""What Theorem 3.2(c) removes from the flat of preserved laws, and the single-point case.

For q >= 2 channels, under A0 with g~ in the reachable subspace V_U, Theorem 3.2(c) gives the identified
set as P_U minus the closed ray {c g~ : c <= 0}. The ray meets the flat P_U = {m : A'm + g~ in im U} in
one of four ways:
  - g~ in im U and A'g~ in im U:      the whole closed ray (a closed half-line);
  - g~ in im U, A'g~ not in im U:     the origin only;
  - g~ not in im U:                   at most one c, and c != 0, so one point c g~ with c < 0, or nothing.
This script checks, in exact rational arithmetic (sympy), one instance of each case with p = 3, q = 2, and,
for the single-point case (the referee's example A' = diag(-1,-2,-3), g~ = (1,1,1), U = [(2,3,4), (1,0,0)]),
searches numerically for a Hurwitz A' - UF with (A' - UF) m = -g~ at the excluded point and near it.
Seed 20261233. Run:  python checks_excluded_point.py > checks_excluded_point_output.txt
"""
import numpy as np
import sympy as sp
from scipy.optimize import minimize

SEED = 20261233


def in_span(U, v):
    return sp.Matrix.hstack(U, v).rank() == U.rank()


def ray_meets_flat(A, g, U):
    """Exact set of c with c*A*g + g in im U, as 'all', a list of values, or []."""
    c = sp.symbols("c")
    if in_span(U, g):
        return "all" if in_span(U, A * g) else [sp.Integer(0)]
    # Solve c*A g + g = U x for (c, x).
    x = sp.symbols("x0:%d" % U.shape[1])
    eqs = list(c * A * g + g - U * sp.Matrix(x))
    sol = sp.solve(eqs, [c, *x], dict=True)
    return [s[c] for s in sol]


def excluded(A, g, U):
    r = ray_meets_flat(A, g, U)
    if r == "all":
        return "closed half-line {c g: c <= 0}"
    pts = [v for v in r if v <= 0]
    if not pts:
        return "nothing"
    if pts == [0]:
        return "the origin only"
    return "one point, c = %s (c g~ = %s)" % (pts[0], list(pts[0] * g))


def reach_dim(A, U):
    p = A.shape[0]
    return sp.Matrix.hstack(*[A**j * U for j in range(p)]).rank()


A = sp.diag(-1, -2, -3)
cases = {
    "single point (referee's example)": (A, sp.Matrix([1, 1, 1]), sp.Matrix([[2, 1], [3, 0], [4, 0]])),
    "origin only": (A, sp.Matrix([1, 1, 1]), sp.Matrix([[1, 1], [1, 0], [1, 0]])),
    "closed half-line": (A, sp.Matrix([1, 1, 0]), sp.Matrix([[1, 0], [0, 1], [0, 0]])),
    "nothing": (A, sp.Matrix([1, 1, 1]), sp.Matrix([[0, 1], [1, 0], [2, 0]])),
}
print("Theorem 3.2(c): the part of the ray {c g~ : c <= 0} inside the flat, exact arithmetic")
for name, (Ai, gi, Ui) in cases.items():
    print("  %-34s dim V_U = %d, g~ in im U: %s, A'g~ in im U: %s -> excluded: %s" % (
        name, reach_dim(Ai, Ui), in_span(Ui, gi), in_span(Ui, Ai * gi), excluded(Ai, gi, Ui)))

# Numerical search on the referee's example: at m = -g~ no Hurwitz A' - UF exists (A g~ = g~ forces the
# eigenvalue 1); at flat points near -g~ one is found. F is parametrised so that F m = s, the unique s with
# U s = A'm + g~, plus a free part G that vanishes on m.
An = np.diag([-1.0, -2.0, -3.0])
gn = np.ones(3)
Un = np.array([[2.0, 1.0], [3.0, 0.0], [4.0, 0.0]])
rng = np.random.default_rng(SEED)


def best_abscissa(m, restarts=20):
    s, *_ = np.linalg.lstsq(Un, An @ m + gn, rcond=None)
    assert np.allclose(Un @ s, An @ m + gn)
    P = np.eye(3) - np.outer(m, m) / (m @ m)
    F0 = np.outer(s, m) / (m @ m)

    def absc(gv):
        F = F0 + gv.reshape(2, 3) @ P
        return np.max(np.linalg.eigvals(An - Un @ F).real)

    best = np.inf
    for _ in range(restarts):
        r = minimize(absc, rng.normal(scale=3.0, size=6), method="Nelder-Mead",
                     options={"maxiter": 4000, "xatol": 1e-10, "fatol": 1e-12})
        best = min(best, r.fun)
    return best


# Directions of the flat: A'^{-1} im U.
D = np.linalg.solve(An, Un)
D /= np.linalg.norm(D, axis=0)
m_star = -gn
print("Numerical search, referee's example, seed %d" % SEED)
print("  at m = -g~: smallest spectral abscissa found %.4f (theory: at least 1)" % best_abscissa(m_star))
found = 0
for k in range(20):
    d = D @ rng.normal(size=2)
    m = m_star + 0.05 * np.linalg.norm(m_star) * d / np.linalg.norm(d)
    found += best_abscissa(m) < 0
print("  at relative distance 0.05 from -g~ in the flat: Hurwitz found in %d of 20" % found)
