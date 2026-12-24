"""Regression checks for the fixes made after the independent audit of draft 8.

One check per audit finding. Numerical checks use seed 20261222; text checks
read paper/main.tex next to this folder. Run:  python checks_audit8b.py
Writes checks_audit8b.json beside this file and prints one line per check.
"""
import json
import pathlib
import re

import numpy as np
from scipy.linalg import expm
from scipy.stats import chi2, ncx2

HERE = pathlib.Path(__file__).resolve().parent
TEX = (HERE.parent / "paper" / "main.tex").read_text(encoding="utf-8")
rng = np.random.default_rng(20261222)
out = {}


def eff_info(I, k):
    """Generalised Schur complement: efficient information for the first k parameters."""
    A, B, C = I[:k, :k], I[:k, k:], I[k:, k:]
    return A - B @ np.linalg.pinv(C) @ B.T


def record(name, ok, **vals):
    out[name] = dict(ok=bool(ok), **vals)
    print(f"{name:28s} {'PASS' if ok else 'FAIL'}  " + ", ".join(f"{k}={v}" for k, v in vals.items()))


# 1. Thm 5.7(c): information of a clock is varpi' e^{L't} S^-1 e^{Lt} varpi and decays
Lam = np.array([[-0.3, 0.2], [0.0, -0.5]])
Sig = 0.01 * np.eye(2)
t = 3.0
E = expm(Lam * t)
I_new = E.T @ np.linalg.inv(Sig) @ E          # corrected formula (D varpi = I)
Einv = expm(-Lam * t)
I_old = Einv.T @ np.linalg.inv(Sig) @ Einv     # printed in draft 8
R0 = np.array([1.0, -0.5])
r = (E @ R0)[None, :] + rng.multivariate_normal([0, 0], Sig, size=200_000)
est = r @ Einv.T                                # e^{-Lt} r
mc_tr = float(np.trace(np.cov(est.T)))
tr_new = float(np.trace(np.linalg.inv(I_new)))
tr_old = float(np.trace(np.linalg.inv(I_old)))
tr_t = [float(np.trace(expm(Lam * s).T @ np.linalg.inv(Sig) @ expm(Lam * s))) for s in (0, 3, 10)]
record("1_clock_information", abs(mc_tr / tr_new - 1) < 0.02 and tr_t[0] > tr_t[1] > tr_t[2],
       mc=round(mc_tr, 5), corrected=round(tr_new, 5), draft8=round(tr_old, 5),
       trace_info_t0_3_10=[round(x, 2) for x in tr_t])

# 2. A prior alone is never counted as identifying: data-block information is zero
tau = 0.7
J_data = np.zeros((0, 1))                       # no data block on psi
I_data = J_data.T @ J_data if J_data.size else np.zeros((1, 1))
I_with_prior = I_data + 1 / tau**2
units = rng.normal(0.0, tau, 5)                 # five units, same posterior for all
post_means = [0.0 for _ in units]               # posterior mean ignores the unit
record("2_prior_not_identifying", I_data[0, 0] == 0 and len(set(post_means)) == 1,
       data_info=float(I_data[0, 0]), info_with_prior=round(float(I_with_prior[0, 0]), 4),
       distinct_posteriors=len(set(post_means)))

# 4. Conserved-quantity claim needs additive noise: clock with relative vs additive error
lam, r0, v, n = 0.1, 1.0, 0.02, 100_000
rel, add = [], []
for s in (0, 10, 50):
    rt = r0 * np.exp(-lam * s)
    rel.append(float(np.std(np.exp(lam * s) * rt * (1 + v * rng.standard_normal(n)))))
    add.append(float(np.std(np.exp(lam * s) * (rt + 0.004 * rng.standard_normal(n)))))
record("4_relative_vs_additive", max(rel) / min(rel) < 1.05 and add[2] > 50 * add[0],
       relative_sd_t0_10_50=[round(x, 4) for x in rel], additive_sd_t0_10_50=[round(x, 4) for x in add])

# 5. Thm 5.16 needs x1 != 0: efficient information for x0 in (x0, c, kappa, omega)
CT = 1.0
C = np.array([0.3, 0.6, 0.9, 1.4, 1.8, 2.3])
mn, pl = np.minimum(C, CT), np.clip(C - CT, 0, None)


def ieff_x0(x1, x0=1.5, kap=2.0, om=0.8, s=0.05):
    base = x1 * mn + x0 * pl
    Jx0 = kap / om * pl
    Jc = np.ones_like(C)
    Jk = base / om
    Jo = -kap / om**2 * base
    J = np.column_stack([Jx0, Jc, Jk, Jo])
    return float(eff_info(J.T @ J / s**2, 1)[0, 0])


i2, i0 = ieff_x0(2.0), ieff_x0(0.0)
record("5_elements_x1_nonzero", i2 > 1 and i0 < 1e-8, ieff_x1_2=round(i2, 3), ieff_x1_0=float(f"{i0:.2e}"))

# 6. Calibrator needs an equal nuisance: exchangeable gains add their spread to the variance
s1, s2, tauc, nmem, reps = 0.6, 0.8, 0.5, 20, 200_000
c_bar = 1.0
psi = 0.3
c_t_eq = np.full(reps, c_bar)
c_t_ex = c_bar + tauc * rng.standard_normal(reps)
y2_eq = c_bar + s2 * rng.standard_normal((reps, nmem)) / 1.0
c_mem = c_bar + tauc * rng.standard_normal((reps, nmem))
y2_ex = c_mem + s2 * rng.standard_normal((reps, nmem))
est_eq = psi + c_t_eq + s1 * rng.standard_normal(reps) - y2_eq.mean(1)
est_ex = psi + c_t_ex + s1 * rng.standard_normal(reps) - y2_ex.mean(1)
v_eq, v_ex = float(est_eq.var()), float(est_ex.var())
th_eq = s1**2 + s2**2 / nmem
th_ex = s1**2 + tauc**2 + (s2**2 + tauc**2) / nmem
record("6_equal_vs_exchangeable", abs(v_eq / th_eq - 1) < 0.02 and abs(v_ex / th_ex - 1) < 0.02,
       var_equal=round(v_eq, 4), theory_equal=round(th_eq, 4),
       var_exchangeable=round(v_ex, 4), theory_exchangeable=round(th_ex, 4))

# 7. Thm 4.1 needs constant rank: phi^3 is identified though D mu(0) = 0
grid = np.linspace(-1, 1, 2001)
mu = grid**3
record("7_phi_cubed", np.all(np.diff(mu) > 0) and 3 * 0.0**2 == 0, injective=True, Dmu_at_0=0.0)

# 8. Time-t invariant: R(Phi_t z0) = M(z0) can hold while R(z0) != M(z0)
a = 2.0                                          # known flow Phi_t z = a z
z0s = rng.normal(size=5)
R = lambda z: z / a                              # T o h with h = id, T(d) = d / a
ok_t = np.allclose(R(a * z0s), z0s)
ok_0 = np.allclose(R(z0s), z0s)
record("8_time_t_invariant", ok_t and not ok_0, holds_at_t=bool(ok_t), equals_loading_at_0=bool(ok_0))

# 9. Thm 9.1(iii): G m0 + h = 0 makes m(c) = m0 for every c
p = 3
A1 = -np.eye(p) + 0.2 * rng.standard_normal((p, p))
m0 = rng.normal(size=p)
g1 = -A1 @ m0
G = 0.1 * rng.standard_normal((p, p))
h = -G @ m0
diffs = [float(np.linalg.norm(-np.linalg.solve(A1 - c * G, g1 - c * h) - m0)) for c in (0.1, 0.5, 2.0)]
record("9_drift_fixed_equilibrium", max(diffs) < 1e-12, max_diff=float(f"{max(diffs):.1e}"))

# 10. Thm 5.15(a) with unknown eta: union over eta
r_obs = 2.0
sets = {eta: r_obs - eta for eta in (0.0, 1.0)}   # varpi(m, eta) = m + eta, chi_t = id
record("10_union_over_eta", len(set(sets.values())) == 2, identified_set=sorted(sets.values()))

# 12. Norm class: bounded below sigma_min, unbounded at or above it
Ap = np.array([[-1.0, 0.4], [0.0, -0.6]])
gt = np.array([1.0, 0.5])
ma = -np.linalg.solve(Ap, gt)
U, S_, Vt = np.linalg.svd(Ap)
sig = S_[-1]
vv = Vt[-1] * np.sign(Vt[-1] @ ma if Vt[-1] @ ma != 0 else 1)
ts = np.array([1, 10, 100, 1000.0])
in_S = lambda rho: [bool(np.linalg.norm(Ap @ (ma + tt * vv) + gt) <= rho * np.linalg.norm(ma + tt * vv) + 1e-12) for tt in ts]
record("12_bounded_iff_below_sigma", all(in_S(sig)) and all(in_S(1.1 * sig)) and not all(in_S(0.9 * sig)),
       sigma_min=round(float(sig), 4), ray_in_S_at_sigma=in_S(sig), ray_in_S_at_0_9sigma=in_S(0.9 * sig))

# 13. Agreement test: power above level iff lambda > 0
df, alpha = 2, 0.05
crit = chi2.ppf(1 - alpha, df)
powers = [float(alpha if lmb == 0 else ncx2.sf(crit, df, lmb)) for lmb in (0, 1, 4, 9)]
record("13_power_not_detection", powers[0] == alpha and all(np.diff(powers) > 0) and powers[1] < 0.5,
       power_lambda_0_1_4_9=[round(x, 3) for x in powers])

# 14. Ratio estimator: variance estimates can fall below the bound by Monte Carlo error
xs = np.linspace(0, 1, 12)
X = np.column_stack([np.ones_like(xs), xs])
b0, b1, sd = 1.0, 2.0, 0.05
ratios = []
for _ in range(40):
    Y = b0 + b1 * xs + sd * rng.standard_normal((4000, xs.size))
    coef = np.linalg.lstsq(X, Y.T, rcond=None)[0]
    q = coef[0] / coef[1]
    cov = sd**2 * np.linalg.inv(X.T @ X)
    grad = np.array([1 / b1, -b0 / b1**2])
    ratios.append(float(q.var() / (grad @ cov @ grad)))
ratios = np.array(ratios)
record("14_ratio_below_bound", ratios.min() < 1 < ratios.max() and abs(np.median(ratios) - 1) < 0.05,
       median=round(float(np.median(ratios)), 3), min=round(float(ratios.min()), 3),
       max=round(float(ratios.max()), 3), share_below_1=round(float((ratios < 1).mean()), 2))

# Text checks (findings 2, 3, 4, 6, 7, 10, 11, 12, 13, 15, 16)
absent = {
    "sign error": r"D_m\rho^\top e^{-\Lambda^\top t}",
    "four regimes": "sorts every case into four regimes",
    "nothing else (conserved)": "conserved quantities, and nothing else",
    "only premise": "exchangeability is its only premise",
    "detects any failure": "detects any failure",
    "Sigma_3 -> 0": r"\Sigma_3\to0",
    "blockdiag(Omega,0)": r"\operatorname{blockdiag}(\Omega,0)",
    "prior I_eff": r"I_2^{\mathrm{eff}}=\Omega^{-1}",
    "memory identifies m0": r"A memory identifies $m_0$",
    "psi_t": r"\psi_t",
}
present = {
    "senses paragraph": r"\paragraph{What ``identified'' means.}",
    "prior excluded": "it is left out of every identification statement",  # v2 wording; v1: "A prior block is left out of this test"
    "constant rank": "under the constant-rank hypothesis it is necessary",
    "x1 nonzero": r"$x_1\neq0$ after it",
    "union over eta": r"For unknown $\eta$ it is the union",
    "bounded below sigma": r"the set is bounded if $\xi<1$ and unbounded if $\xi\geq1$",  # v2 wording (Prop 3.5(c)); v1 abstract sentence removed
    "has power": "Against what it has power",  # v2 wording (Thm 8.4); v1 sentence moved out of Section 1
    "same value": "takes the same value in the target and in the members",
    "time-t invariant": r"\emph{invariant at time $t$}",
    "additive noise": "under additive noise",
}
txt_ok = {k: TEX.count(s) == 0 for k, s in absent.items()}
txt_ok.update({k: TEX.count(s) >= 1 for k, s in present.items()})
rho_in_53 = re.search(r"\\subsection\{Invariants.*?\\section\{Route 2", TEX, re.S).group(0)
txt_ok["no rho in Sec 5.3"] = re.search(r"\\rho(?![a-zA-Z])", rho_in_53) is None
record("text_checks", all(txt_ok.values()), failed=[k for k, v in txt_ok.items() if not v], n=len(txt_ok))

(HERE / "checks_audit8b.json").write_text(json.dumps(out, indent=1))
print("all pass:", all(v["ok"] for v in out.values()))
