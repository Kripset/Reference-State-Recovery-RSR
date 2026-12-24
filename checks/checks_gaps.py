"""Checks for the results of Paper 1 that had no row of their own in Supplementary Section S2.

Seed 20261232. Writes checks_gaps.json next to this file; the printed lines are in checks_gaps_output.txt.
Each check computes the quantity a second way (simulation, a construction tested against its defining
property, or a direct solve), as S2 asks. Floating point and Monte Carlo: these checks can expose an error,
they prove nothing.

  A  Proposition 2.2 (master identity): (a) the identity, (b) the error bound.
  B  Theorem 4.2 (efficient information): the projector formula against the Schur complement, the
     two-unknown sine formula, the variance of the efficient estimator by simulation, and the zero case.
  C  Corollary 5.8 (conservation and balance laws): both directions, under piecewise-constant alterations.
  D  Theorem 5.13 (what an invariant escapes): (a) gauge closed by a linear invariant on the channel's flat,
     (b) clock with relative error has no horizon, an additive floor brings one back, (c) calibration rank rule.
  E  Corollary 8.9 (bias and detection separate): bias depends only on P_X delta, the residual test only on
     (I - P_X) delta, a nuisance-span fault leaves psi unbiased.
  F  Theorem 9.1(c), (d) and Eqs. (32) to (34): the two forms of the criterion agree, the bound does not depend
     on the basis N, and the constrained estimator attains it.
"""
import json
import os

import numpy as np
from scipy.linalg import expm, null_space
from scipy.stats import chi2, ncx2

D = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(20261232)
out = {}


def hurwitz(p, margin=0.2):
    """A random Hurwitz matrix: a random matrix shifted left of its spectral abscissa."""
    M = rng.normal(size=(p, p))
    return M - (np.max(np.linalg.eigvals(M).real) + margin + rng.uniform(0, 1)) * np.eye(p)


def proj(X):
    Q, _ = np.linalg.qr(X)
    return Q @ Q.T


# ---------------------------------------------------------------- A. Proposition 2.2
id_err, bound_ratio = 0.0, 0.0
for _ in range(2000):
    p = rng.integers(2, 7)
    A = hurwitz(p)
    g = rng.normal(size=p)
    Delta = 0.5 * rng.normal(size=(p, p))
    b = rng.normal(size=p)
    Ap, gt = A + Delta, g + b                 # altered system: A' = A + Delta, g~ = g + b
    if abs(np.linalg.det(Ap)) < 1e-6:
        continue
    m0 = -np.linalg.solve(A, g)
    ma = -np.linalg.solve(Ap, gt)
    lhs1 = Ap @ m0 + gt
    e1 = np.linalg.norm(lhs1 - (Delta @ m0 + b)) / (1 + np.linalg.norm(lhs1))
    e2 = np.linalg.norm((m0 - ma) - np.linalg.solve(Ap, Delta @ m0 + b)) / (1 + np.linalg.norm(m0 - ma))
    id_err = max(id_err, e1, e2)
    # (b) any candidate (A^, g^) with A^ invertible
    Ah = A + 0.3 * rng.normal(size=(p, p))
    gh = g + 0.3 * rng.normal(size=p)
    smin = np.linalg.svd(Ah, compute_uv=False)[-1]
    if smin < 1e-3:
        continue
    mh = -np.linalg.solve(Ah, gh)
    rhs = (np.linalg.norm(Ah - A, 2) * np.linalg.norm(m0) + np.linalg.norm(gh - g)) / smin
    bound_ratio = max(bound_ratio, np.linalg.norm(mh - m0) / rhs)
out["A_master_identity"] = {"draws": 2000, "max_relative_identity_error": id_err,
                            "max_error_over_bound": bound_ratio, "pass": bool(id_err < 1e-10 and bound_ratio <= 1)}
print(f"A  Prop 2.2: identity error {id_err:.1e}; largest error/bound {bound_ratio:.3f} (must be <= 1)")

# ---------------------------------------------------------------- B. Theorem 4.2
schur_err, sine_err = 0.0, 0.0
for _ in range(1000):
    n, k = rng.integers(4, 12), rng.integers(1, 4)
    J = rng.normal(size=(n, 1 + k))
    L = rng.normal(size=(n, n)); S = L @ L.T + 0.5 * np.eye(n)
    W = np.linalg.cholesky(np.linalg.inv(S)).T  # W = Sigma^{-1/2} up to rotation
    Jt = W @ J
    Ieff = float(np.sum(((np.eye(n) - proj(Jt[:, 1:])) @ Jt[:, :1]) ** 2))
    Ifull = J.T @ np.linalg.solve(S, J)
    schur = 1.0 / np.linalg.inv(Ifull)[0, 0]
    schur_err = max(schur_err, abs(Ieff - schur) / schur)
    # sine formula, Sigma = s^2 I and scalar nuisance
    s = rng.uniform(0.2, 2)
    a, c = rng.normal(size=n), rng.normal(size=n)
    I1 = float(np.sum(((np.eye(n) - proj(c[:, None] / s)) @ (a / s)) ** 2))
    cos = a @ c / np.linalg.norm(a) / np.linalg.norm(c)
    I2 = np.linalg.norm(a) ** 2 * (1 - cos ** 2) / s ** 2
    sine_err = max(sine_err, abs(I1 - I2) / I2)
# simulation: the GLS estimate of psi has variance 1/Ieff
n, k = 8, 2
J = rng.normal(size=(n, 1 + k)); L = rng.normal(size=(n, n)); S = L @ L.T + 0.5 * np.eye(n)
Si = np.linalg.inv(S); Ifull = J.T @ Si @ J
Ieff = 1.0 / np.linalg.inv(Ifull)[0, 0]
phi = np.array([0.7, -1.2, 0.4])
R = 200000
Y = (J @ phi)[None, :] + rng.normal(size=(R, n)) @ np.linalg.cholesky(S).T
est = np.linalg.solve(Ifull, J.T @ Si @ Y.T)[0]
var_ratio = float(np.var(est) * Ieff)
# zero case: J_psi in the span of J_nu
Jz = J.copy(); Jz[:, 0] = J[:, 1:] @ np.array([0.3, -2.0])
Iz = float(np.sum(((np.eye(n) - proj(np.linalg.cholesky(Si).T @ Jz[:, 1:])) @ (np.linalg.cholesky(Si).T @ Jz[:, :1])) ** 2))
rank_full = int(np.linalg.matrix_rank(Jz.T @ Si @ Jz))
out["B_efficient_information"] = {"projector_vs_schur_max_rel_err": schur_err, "sine_formula_max_rel_err": sine_err,
                                  "simulated_variance_times_Ieff": var_ratio, "zero_case_Ieff": Iz,
                                  "zero_case_rank_of_information": rank_full,
                                  "pass": bool(schur_err < 1e-9 and sine_err < 1e-9 and abs(var_ratio - 1) < 0.02 and Iz < 1e-10 and rank_full == 2)}
print(f"B  Thm 4.2: projector vs Schur {schur_err:.1e}; sine formula {sine_err:.1e}; Var(psi^) * Ieff = {var_ratio:.4f} "
      f"({R} draws); zero case Ieff {Iz:.1e}, information rank {rank_full} of 3")


# ---------------------------------------------------------------- C. Corollary 5.8
def flow(z, B, f, t):
    """z(t) for dz/dt = B z + f, exactly, through the augmented exponential."""
    p = len(z)
    M = np.zeros((p + 1, p + 1)); M[:p, :p] = B; M[:p, p] = f
    return (expm(M * t) @ np.append(z, 1.0))[:p]


cons_err, bal_err, nec_min = 0.0, 0.0, np.inf
for _ in range(300):
    p = rng.integers(3, 7)
    ell = rng.normal(size=p)
    Pl = np.eye(p) - np.outer(ell, ell) / (ell @ ell)
    j = rng.normal()
    fam_B = [Pl @ rng.normal(size=(p, p)) for _ in range(4)]          # ell^T B_gamma = 0
    fam_f0 = [Pl @ rng.normal(size=p) for _ in range(4)]               # ell^T f_gamma = 0
    fam_fj = [f + j * ell / (ell @ ell) for f in fam_f0]               # ell^T f_gamma = j
    z0 = rng.normal(size=p)
    za, zb, T = z0.copy(), z0.copy(), 0.0
    for _ in range(6):                                                 # piecewise-constant alteration
        g_ = rng.integers(4); dt = rng.uniform(0.05, 0.4)
        za = flow(za, 0.3 * fam_B[g_], fam_f0[g_], dt)
        zb = flow(zb, 0.3 * fam_B[g_], fam_fj[g_], dt)
        T += dt
    sc = 1 + abs(ell @ z0)
    cons_err = max(cons_err, abs(ell @ za - ell @ z0) / sc)
    bal_err = max(bal_err, abs(ell @ zb - ell @ z0 - j * T) / sc)
    # necessity: one admissible gamma with ell^T B != 0 (or ell^T f != 0) moves ell^T z for a generic start
    Bbad = fam_B[0] + np.outer(ell, rng.normal(size=p)) / (ell @ ell)
    zc = flow(z0, Bbad, fam_f0[0], 0.3)
    fbad = fam_f0[0] + 0.5 * ell / (ell @ ell)
    zd = flow(z0, fam_B[0], fbad, 0.3)
    nec_min = min(nec_min, abs(ell @ zc - ell @ z0) / sc, abs(ell @ zd - ell @ z0) / sc)
out["C_conservation_balance"] = {"systems": 300, "conserved_max_rel_change": cons_err,
                                 "balance_max_rel_error": bal_err, "broken_row_min_rel_change": float(nec_min),
                                 "pass": bool(cons_err < 1e-10 and bal_err < 1e-10 and nec_min > 1e-6)}
print(f"C  Cor 5.8: conserved row changes by at most {cons_err:.1e}; balance law error {bal_err:.1e}; "
      f"with ell^T B or ell^T f broken the row moves by at least {nec_min:.2e} (relative)")

# ---------------------------------------------------------------- D. Theorem 5.13
# (a) one channel: the flat of preserved laws is m_a + A'^{-1} span(U); a known linear loading closes it.
gauge_err, n_inj = 0.0, 0
for _ in range(1000):
    p = rng.integers(2, 7)
    Ap = hurwitz(p); gt = rng.normal(size=p); U = rng.normal(size=(p, 1))
    ma = -np.linalg.solve(Ap, gt); dirn = np.linalg.solve(Ap, U)[:, 0]
    m0 = ma + rng.normal() * dirn                                         # a point of the flat
    w, eta = rng.normal(size=p), rng.normal()                             # loading varpi(m) = w.m + eta
    r = w @ m0 + eta
    if abs(w @ dirn) < 1e-8:
        continue
    n_inj += 1
    t = (r - eta - w @ ma) / (w @ dirn)
    gauge_err = max(gauge_err, np.linalg.norm(ma + t * dirn - m0) / (1 + np.linalg.norm(m0)))
# (b) scalar clock r(t) = exp(-lam t) r0, read with relative error v; then with an additive floor sigma0
lam, r0, v, s0 = 0.5, 2.0, 0.05, 0.01
ts = [0.0, 2.0, 5.0, 10.0]
rel_rel, rel_floor = [], []
for t in ts:
    rt = np.exp(-lam * t) * r0
    rh = rt * (1 + v * rng.normal(size=100000))
    rel_rel.append(float(np.std(np.exp(lam * t) * rh / r0 - 1)))
    rh2 = rt * (1 + v * rng.normal(size=100000)) + s0 * rng.normal(size=100000)
    rel_floor.append(float(np.std(np.exp(lam * t) * rh2 / r0 - 1)))
pred_floor = [float(np.sqrt(v ** 2 + (s0 * np.exp(lam * t) / r0) ** 2)) for t in ts]


# (c) calibration: R_j = c + kappa (a_j x0 + a'_j)
def solve_cal(y, a, ap, c_known=None):
    """Exact solve of the noise-free data for (c, kappa, x0); None if the columns are dependent."""
    if c_known is None:
        M = np.column_stack([np.ones_like(a), a, ap])
        rhs = y
    else:
        M = np.column_stack([a, ap]); rhs = y - c_known
    if np.linalg.matrix_rank(M, tol=1e-9) < M.shape[1]:
        return None
    coef = np.linalg.lstsq(M, rhs, rcond=None)[0]
    beta, gam = coef[-2], coef[-1]
    return beta / gam


cal_err, cal_nonid, cal_skip = 0.0, 0, 0
for _ in range(1000):
    n = rng.integers(3, 7)
    a, ap = rng.normal(size=n), rng.normal(size=n)
    c, kap, x0 = rng.normal(), rng.normal() + 2.0, rng.normal()
    y = c + kap * (a * x0 + ap)
    cal_err = max(cal_err, abs(solve_cal(y, a, ap) - x0), abs(solve_cal(y, a, ap, c) - x0))
    # dependent case 1, a, a': a' = alpha 1 + beta a. Two parameter values give the same data.
    al, be = rng.normal(), rng.normal()
    ap2 = al + be * a
    # y = c + kappa x0 a + kappa(al + be a) = (c + kappa al) + kappa (x0 + be) a: any kappa' with
    # c' = c + kappa al - kappa' al and x0' = kappa (x0 + be)/kappa' - be reproduces y.
    y2 = c + kap * (a * x0 + ap2)
    kp = kap * 1.7; cp = c + kap * al - kp * al; xp = kap * (x0 + be) / kp - be
    y3 = cp + kp * (a * xp + ap2)
    # (at the single value x0 = -beta the data are constant and x0 is pinned; the theorem is about every value)
    if abs(x0 + be) < 1e-2:
        cal_skip += 1
    elif np.max(np.abs(y2 - y3)) < 1e-10 and abs(xp - x0) > 1e-3:
        cal_nonid += 1
# one invariant (n = 1): y = c + kappa (a x0 + a') is met by a whole curve
a1, ap1, c1, k1, x1 = 1.3, 0.4, 0.2, 1.1, 0.9
y1 = c1 + k1 * (a1 * x1 + ap1)
x_alt = 2.5; k_alt = 0.6; c_alt = y1 - k_alt * (a1 * x_alt + ap1)
one_inv_nonid = bool(abs(c_alt + k_alt * (a1 * x_alt + ap1) - y1) < 1e-12)
out["D_invariant_escapes"] = {
    "a_gauge_closed_max_rel_err": gauge_err, "a_cases_with_injective_loading": n_inj,
    "b_times": ts, "b_relative_error_clock": rel_rel, "b_relative_error_with_floor": rel_floor,
    "b_predicted_with_floor": pred_floor,
    "c_recovery_max_abs_err": cal_err, "c_dependent_cases_not_identified": cal_nonid, "c_dependent_cases_at_the_pinned_value": cal_skip,
    "c_one_invariant_not_identified": one_inv_nonid,
    "pass": bool(gauge_err < 1e-9 and all(abs(x - v) / v < 0.02 for x in rel_rel)
                 and all(abs(x - q) / q < 0.02 for x, q in zip(rel_floor, pred_floor))
                 and cal_err < 1e-8 and cal_nonid + cal_skip == 1000 and one_inv_nonid)}
print(f"D  Thm 5.13: (a) {n_inj} flats closed by a linear invariant, error {gauge_err:.1e}; "
      f"(b) relative error at t = {ts}: {[round(x, 4) for x in rel_rel]} (v = {v}); with additive floor "
      f"{[round(x, 4) for x in rel_floor]} vs {[round(x, 4) for x in pred_floor]}; (c) recovery error {cal_err:.1e}, "
      f"{cal_nonid} of {1000 - cal_skip} dependent designs not identified (the other {cal_skip} sit at the one pinned value), one invariant not identified: {one_inv_nonid}")

# ---------------------------------------------------------------- E. Corollary 8.9
n, d, s, eta = 30, 3, 1.0, 1.0
X = rng.normal(size=(n, d)); PX = proj(X)
dperp = (np.eye(n) - PX) @ rng.normal(size=n); dperp *= 1.5 / np.linalg.norm(dperp)
deltas = {"perp_only": dperp, "perp_plus_span": dperp + X @ np.array([0.8, -0.5, 0.3]),
          "perp_plus_more_span": dperp + X @ np.array([-1.6, 1.0, 2.0]),
          "nuisance_span_only": X @ np.array([0.0, 1.0, -0.7])}
phi = np.array([0.5, -1.0, 2.0])
R = 100000
E_ = rng.normal(size=(R, n)) * s
crit = chi2.ppf(0.95, n - d)
resE = {}
for name, dl in deltas.items():
    Y = (X @ phi + eta * dl)[None, :] + E_                 # same noise draws for every fault
    est = np.linalg.lstsq(X, Y.T, rcond=None)[0].T
    rss = np.sum(((np.eye(n) - PX) @ Y.T) ** 2, axis=0) / s ** 2
    bias_sim = est.mean(axis=0) - phi
    bias_formula = eta * np.linalg.solve(X.T @ X, X.T @ dl)
    nc = eta ** 2 * np.linalg.norm((np.eye(n) - PX) @ dl) ** 2 / s ** 2
    resE[name] = {"bias_simulated": bias_sim.round(4).tolist(), "bias_formula": bias_formula.round(4).tolist(),
                  "rejection_rate": float(np.mean(rss > crit)),
                  "power_formula": float(ncx2.sf(crit, n - d, nc)) if nc > 0 else 0.05,
                  "rss_sum": float(rss.sum())}
same_rss = len({round(v["rss_sum"], 6) for k, v in resE.items() if k != "nuisance_span_only"}) == 1
psi_unbiased = abs(resE["nuisance_span_only"]["bias_simulated"][0]) < 0.01
out["E_bias_detection_separate"] = {"faults": resE, "same_residuals_for_same_perp_part": same_rss,
                                    "nuisance_span_fault_leaves_psi_unbiased": psi_unbiased,
                                    "pass": bool(same_rss and psi_unbiased and all(
                                        np.max(np.abs(np.array(v["bias_simulated"]) - v["bias_formula"])) < 0.01
                                        and abs(v["rejection_rate"] - v["power_formula"]) < 0.01 for v in resE.values()))}
print("E  Cor 8.9: " + "; ".join(f"{k}: bias psi {v['bias_simulated'][0]:+.3f} (formula {v['bias_formula'][0]:+.3f}), "
                                 f"rejection {v['rejection_rate']:.4f} (formula {v['power_formula']:.4f})" for k, v in resE.items())
      + f"; identical residuals for the three faults with the same (I-P_X)delta: {same_rss}")

# ---------------------------------------------------------------- F. Theorem 9.1(c), (d), Eqs. (32)-(34)
agree, basis_err, n_id = 0, 0.0, 0
for _ in range(2000):
    d = rng.integers(2, 7)
    r_ = rng.integers(0, d + 1)
    G = rng.normal(size=(d, r_)); I = G @ G.T                              # PSD, rank r_
    kc = rng.integers(0, d)
    C = rng.normal(size=(kc, d)) if kc > 0 else np.zeros((0, d))
    N = null_space(C) if kc > 0 else np.eye(d)
    M = N.T @ I @ N
    f1 = bool(np.min(np.linalg.eigvalsh(M)) > 1e-9) if M.size else True
    K = np.column_stack([N, null_space(I)]) if null_space(I).size else N
    f2 = bool(np.linalg.matrix_rank(K, tol=1e-9) == N.shape[1] + null_space(I).shape[1])
    agree += (f1 == f2)
    if f1 and M.size:
        n_id += 1
        Rb = rng.normal(size=(N.shape[1], N.shape[1])) + 3 * np.eye(N.shape[1])
        N2 = N @ Rb
        B1 = N @ np.linalg.solve(M, N.T)
        B2 = N2 @ np.linalg.solve(N2.T @ I @ N2, N2.T)
        basis_err = max(basis_err, np.linalg.norm(B1 - B2) / np.linalg.norm(B1))
# attainment: y = J psi + e, exact rows C psi = v; constrained GLS covariance equals the bound
d, n = 4, 6
J = rng.normal(size=(n, d)); J[:, 3] = J[:, 0] + J[:, 1]                 # one direction unidentified by data
C = np.array([[1.0, 1.0, -1.0, 0.5]]); vC = np.array([0.3])
psi = np.array([1.0, -0.5, 0.2, 0.0]); psi[3] = (vC[0] - psi[0] - psi[1] + psi[2]) / 0.5
I = J.T @ J
N = null_space(C)
bound = N @ np.linalg.solve(N.T @ I @ N, N.T)
ident = bool(np.min(np.linalg.eigvalsh(N.T @ I @ N)) > 1e-9) and np.linalg.matrix_rank(I) < d
p0 = np.linalg.lstsq(C, vC, rcond=None)[0]
R = 200000
Y = (J @ psi)[None, :] + rng.normal(size=(R, n))
uh = np.linalg.solve(N.T @ I @ N, N.T @ J.T @ (Y - (J @ p0)[None, :]).T)
est = (p0[:, None] + N @ uh).T
cov = np.cov(est.T)
attain = float(np.linalg.norm(cov - bound) / np.linalg.norm(bound))
out["F_one_display"] = {"cases": 2000, "forms_agree": int(agree), "identified_cases": n_id,
                        "basis_change_max_rel_err": basis_err,
                        "example_data_alone_singular_but_identified": ident,
                        "constrained_estimator_cov_vs_bound_rel_err": attain,
                        "pass": bool(agree == 2000 and basis_err < 1e-6 and ident and attain < 0.02)}
print(f"F  Thm 9.1(c),(d), Eqs. (32)-(34): the two forms agree in {agree} of 2000; bound unchanged under change of "
      f"basis to {basis_err:.1e} ({n_id} identified cases); example with singular data information but identified: "
      f"{ident}; constrained estimator covariance vs bound {attain:.4f} ({R} draws)")

out["all_pass"] = all(bool(v["pass"]) for k, v in out.items() if isinstance(v, dict))
json.dump(out, open(os.path.join(D, "checks_gaps.json"), "w"), indent=1, default=lambda o: o.item())
print("all pass:", out["all_pass"])
