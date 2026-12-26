"""Checks for the route diagrams (Proposition on route diagrams) and the four
worked examples of Section 8 (seed 20261224).

Run:  python checks_diagrams.py   -> writes checks_diagrams.json beside this file
Needs numpy.

A diagram has one node per unknown and one edge per scalar datum that loads on
at most two unknowns. A datum y = a*x_i + b*x_j + e, e ~ N(0, s^2), is an edge
i -> j with weight w = a^2/s^2 and gain g = -b/a; a datum y = a*x_i + e is an
edge from i to ground with weight a^2/s^2. Its information is
w (e_i - g e_j)(e_i - g e_j)^T, or w e_i e_i^T for a ground edge.
"""
import json
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
rng = np.random.default_rng(20261224)
out = {}


def info(n, edges):
    """edges: (i, j, w, g); j=None means a ground edge."""
    I = np.zeros((n, n))
    for i, j, w, g in edges:
        v = np.zeros(n)
        v[i] = 1.0
        if j is not None:
            v[j] = -g
        I += w * np.outer(v, v)
    return I


def eff(I, t):
    """Efficient information for node t (generalised Schur complement)."""
    o = [k for k in range(I.shape[0]) if k != t]
    if not o:
        return I[t, t]
    return I[t, t] - I[t, o] @ np.linalg.pinv(I[np.ix_(o, o)]) @ I[o, t]


def component(n, edges, t):
    adj = {k: set() for k in range(n)}
    for i, j, w, g in edges:
        if j is not None:
            adj[i].add(j)
            adj[j].add(i)
    seen, stack = {t}, [t]
    while stack:
        k = stack.pop()
        for m in adj[k] - seen:
            seen.add(m)
            stack.append(m)
    return seen


def graph_rule(n, edges, t, tol=1e-9):
    """Rule (a): identified iff the component of t has a ground edge or an
    unbalanced cycle. Balance is tested by propagating potentials v_i = g v_j."""
    comp = component(n, edges, t)
    if any(j is None and i in comp for i, j, w, g in edges):
        return True
    pot = {t: 1.0}
    stack = [t]
    inner = [(i, j, g) for i, j, w, g in edges if j is not None and i in comp]
    while stack:
        k = stack.pop()
        for i, j, g in inner:
            if i == k and j not in pot:
                pot[j] = pot[i] / g
                stack.append(j)
            elif j == k and i not in pot:
                pot[i] = g * pot[j]
                stack.append(i)
    for i, j, g in inner:
        if abs(pot[i] - g * pot[j]) > tol * max(1.0, abs(pot[i])):
            return True  # an unbalanced cycle
    return False


# ---- Rule (a): identification reads off the diagram -------------------------
agree = 0
N = 3000
for trial in range(N):
    n = int(rng.integers(2, 7))
    edges = []
    m = int(rng.integers(1, 2 * n + 1))
    for _ in range(m):
        i = int(rng.integers(n))
        if rng.random() < 0.2:
            edges.append((i, None, float(rng.uniform(0.2, 3)), 0.0))
        else:
            j = int(rng.integers(n))
            if j == i:
                continue
            # half the time draw gains from a potential, so that the graph is balanced
            g = float(rng.choice([-2.0, -1.0, -0.5, 0.5, 1.0, 2.0, 3.0]))
            edges.append((i, j, float(rng.uniform(0.2, 3)), g))
    if trial % 2 == 0:  # make every inner edge consistent with a potential p
        p = rng.choice([-2.0, -1.0, 0.5, 1.0, 2.0], size=n)
        edges = [(i, j, w, (p[i] / p[j]) if j is not None else 0.0) for i, j, w, g in edges]
    t = 0
    by_matrix = eff(info(n, edges), t) > 1e-9
    agree += by_matrix == graph_rule(n, edges, t)
out["rule_a_identification_agreement"] = f"{agree}/{N}"

# ---- Rules (b): series, loop and parallel against the Schur complement ------
errs = []
for _ in range(2000):
    w1, w2 = rng.uniform(0.1, 5, 2)
    g1, g2 = rng.choice([-1, 1], 2) * rng.uniform(0.2, 3, 2)
    # series: t -> c (w1, g1), c -> ground (w2): nodes t=0, c=1
    I = info(2, [(0, 1, w1, g1), (1, None, w2, 0.0)])
    errs.append(abs(eff(I, 0) - w1 * w2 / (w1 * g1**2 + w2)))
    # loop: two edges t -> c with gains g1 != g2
    I = info(2, [(0, 1, w1, g1), (0, 1, w2, g2)])
    errs.append(abs(eff(I, 0) - w1 * w2 * (g1 - g2) ** 2 / (w1 * g1**2 + w2 * g2**2)))
    # parallel ground edges
    I = info(1, [(0, None, w1, 0.0), (0, None, w2, 0.0)])
    errs.append(abs(eff(I, 0) - (w1 + w2)))
out["rules_b_max_abs_err"] = float(f"{max(errs):.2e}")

# ---- Worked example 1: complementary routes (shared offset) -----------------
# Route 1: y1 = psi + c + e1, s1 = 6. Route 2: four gauges y2j = c + e2j, s2 = 8.
s1, s2, n2 = 6.0, 8.0, 4
J = np.array([[1, 1]] + [[0, 1]] * n2, float)
Sig = np.diag([s1**2] + [s2**2] * n2)
I = J.T @ np.linalg.inv(Sig) @ J
I1 = np.outer([1, 1], [1, 1]) / s1**2
I2 = np.outer([0, 1], [0, 1]) * n2 / s2**2
w1, w2 = 1 / s1**2, n2 / s2**2
series = w1 * w2 / (w1 * 1.0 + w2)
psi, c = 400.0, 25.0
draws = rng.normal(size=(200000, 1 + n2))
y = np.column_stack([psi + c + s1 * draws[:, 0], c + s2 * draws[:, 1:]])
est = y[:, 0] - y[:, 1:].mean(1)
one = y[0, 0] - y[0, 1:].mean()
out["ex1_complementary"] = {
    "I1_eff": float(eff(I1, 0)), "I2_eff": float(eff(I2, 0)),
    "pooled_I_eff": float(eff(I, 0)), "diagram_series": series,
    "sd_bound": float(np.sqrt(1 / series)), "sd_mc": float(est.std()),
    "one_draw_estimate": round(float(one), 1),
}

# ---- Worked example 2: concurrent validation --------------------------------
# Route 3 (core) sd 0.40 m; Route 2 (cohort) sd 0.30 m; truth 112.0 m.
V3, V2, psi = 0.40**2, 0.30**2, 112.0
H = np.ones((2, 1))
V = np.diag([V3, V2])
Ip = (H.T @ np.linalg.inv(V) @ H).item()
z = np.array([psi + 0.40 * rng.normal(), psi + 0.30 * rng.normal()])
pooled = float((z[0] / V3 + z[1] / V2) / (1 / V3 + 1 / V2))
Q = float((z[0] - z[1]) ** 2 / (V3 + V2))
zz = psi + rng.normal(size=(200000, 2)) * np.sqrt([V3, V2])
Qmc = (zz[:, 0] - zz[:, 1]) ** 2 / (V3 + V2)
out["ex2_validation"] = {
    "pooled_I": Ip, "diagram_parallel": 1 / V3 + 1 / V2,
    "sd_pooled": float(np.sqrt(1 / Ip)), "cycles": 2 - 1,
    "one_draw": [round(float(v), 3) for v in z], "pooled_estimate": round(pooled, 3),
    "Q": round(Q, 3), "Q_mc_mean": float(Qmc.mean()), "Q_mc_P_gt_3.84": float((Qmc > 3.841).mean()),
}

# ---- Worked example 3: two routes (Routes 1 and 3) --------------------------
# Unknowns psi1, psi2. Record: psi1 = 50.0 exactly. Route 1: five readings of
# the difference y_j = psi2 - psi1 + e_j, s = 0.5.
s, n1 = 0.5, 5
J1 = np.array([[-1, 1]] * n1, float)
I1 = J1.T @ J1 / s**2
ker = np.linalg.svd(I1)[2][-1]
C = np.array([[1.0, 0.0]])
Nb = np.array([[0.0], [1.0]])  # basis of ker C
cov = Nb @ np.linalg.inv(Nb.T @ I1 @ Nb) @ Nb.T
psi1, psi2 = 50.0, 57.3
y = psi2 - psi1 + s * rng.normal(size=n1)
out["ex3_two_routes"] = {
    "route1_alone_kernel": [round(float(v), 3) for v in ker * np.sign(ker[0])],
    "route1_alone_identifies": bool(np.linalg.matrix_rank(I1) == 2),
    "with_record_var_psi2": float(cov[1, 1]), "diagram_parallel_w": n1 / s**2,
    "sd_psi2": float(np.sqrt(cov[1, 1])),
    "one_draw_estimate_psi2": round(float(50.0 + y.mean()), 2),
}

# ---- Worked example 4: Route 1 alone (memory read-outs, angle law) ----------
# y_j = kappa (a_j x0 + a'_j) + e_j, a = (1, 0.3), a' = (0.4, 1), kappa = 1,
# x0 = 1, s = 0.05. Linearise at the truth: unknowns (x0, kappa).
a, ap, kap, x0, s = np.array([1.0, 0.3]), np.array([0.4, 1.0]), 1.0, 1.0, 0.05
Jx = kap * a
Jk = a * x0 + ap
J = np.column_stack([Jx, Jk])
I = J.T @ J / s**2
w = Jx**2 / s**2
g = -Jk / Jx
loop = w[0] * w[1] * (g[0] - g[1]) ** 2 / (w[0] * g[0] ** 2 + w[1] * g[1] ** 2)
cos = a @ ap / np.linalg.norm(a) / np.linalg.norm(ap)
th = np.arccos(cos)
# Theorem 5.2(c) relative variance bound, divided out to a variance of x0
al, be = kap * x0, kap
rel = s**2 / (np.linalg.norm(a) ** 2 * np.linalg.norm(ap) ** 2 * np.sin(th) ** 2) * (
    np.linalg.norm(ap) ** 2 / be**2 + 2 * al * (a @ ap) / be**3 + al**2 * np.linalg.norm(a) ** 2 / be**4)
yy = kap * (a * x0 + ap) + s * rng.normal(size=(200000, 2))
X = np.column_stack([a, ap])
coef = np.linalg.solve(X, yy.T)
xhat = coef[0] / coef[1]
y1 = kap * (a * x0 + ap) + s * rng.normal(size=2)
c1 = np.linalg.solve(X, y1)
# a third read-out adds one cycle, so one specification check
a3, ap3 = 0.6, 0.6
out["ex4_route1_alone"] = {
    "pooled_I_eff": float(eff(I, 0)), "diagram_loop": float(loop),
    "thm_angle_bound_var": float(rel), "var_mc": float(xhat.var()),
    "gains": [round(float(v), 3) for v in g], "angle_deg": round(float(np.degrees(th)), 1),
    "sd_bound": float(np.sqrt(1 / loop)),
    "one_draw_estimate": round(float(c1[0] / c1[1]), 3),
    "cycles_two_readouts": 2 - 2, "cycles_three_readouts": 3 - 2,
}

(HERE / "checks_diagrams.json").write_text(json.dumps(out, indent=1))
for k, v in out.items():
    print(k, v)
