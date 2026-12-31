"""CA-125: each RSR route alone, then pooled (Paper 1 v2.1.0 Section 8). Simulation only.

Uses the model and parameters of sim_ca125.py (PLCO fit of the ROCA change-point model).
At screen k the question is: how far is today's value above her baseline? The baseline
estimate is built only from information available before today's value.

Routes (Paper 1 Remark 9.2 sorting):
  Route 3  her screens taken at least L = 2 years before today. With a change-to-diagnosis
           time of N(1.054, 0.314) years and the woman still undiagnosed today, such a screen
           predates the change with probability > 0.99: a record closed before the alteration.
  Route 1  her screen of last year (the post-alteration window): a baseline read-out only
           under the rule "no change had begun by then". Bias if the rule fails.
  Route 2  the population, N(2.337, 0.445^2): a prior on her baseline (prior-assisted only),
           and, in the assay-shift scenario, a cohort that calibrates a nuisance shared by
           every woman measured in the same year (Thm 8.6(a)).
"""
import numpy as np
from scipy.stats import norm
from scipy.optimize import brentq
import sim_ca125 as S

L = 2.0


def c_alpha(r, alpha=0.05):
    """Cor 8.10: c with Phi(c - r) - Phi(-c - r) = 1 - alpha."""
    f = lambda c: norm.cdf(c - r) - norm.cdf(-c - r) - (1 - alpha)
    return brentq(f, 0, 50 + r)


def route_estimates(y, k, times, calib=None):
    """Baseline estimate (mean, variance, identified flag) per route at screen k, from screens < k.

    y: (n, K) log CA-125, NaN after diagnosis. calib: optional (K,) offsets subtracted per screen.
    """
    yy = y if calib is None else y - calib[None, :]
    n = y.shape[0]
    old = [j for j in range(k) if times[k] - times[j] >= L - 1e-9]
    rec = [j for j in range(k) if times[k] - times[j] < L - 1e-9]
    out = {}
    # Route 2 alone: population prior (prior-assisted, never identified)
    out["R2"] = (np.full(n, S.M), np.full(n, S.SB**2), np.zeros(n, bool))
    # Route 3 alone: mean of old screens
    if old:
        m3 = np.nanmean(yy[:, old], 1); v3 = np.full(n, S.SX**2 / len(old))
        out["R3"] = (m3, v3, np.ones(n, bool))
    else:
        out["R3"] = (np.full(n, np.nan), np.full(n, np.inf), np.zeros(n, bool))
    # Route 1 alone: last year's screen(s), flat rule
    if rec:
        m1 = np.nanmean(yy[:, rec], 1); v1 = np.full(n, S.SX**2 / len(rec))
        out["R1"] = (m1, v1, np.ones(n, bool))
    else:
        out["R1"] = (np.full(n, np.nan), np.full(n, np.inf), np.zeros(n, bool))
    # Pooled, data only (Lemma 8.1: disjoint rows, no shared nuisance, information adds)
    p = np.zeros(n); s = np.zeros(n)
    for key in ("R3", "R1"):
        m, v, ok = out[key]
        w = np.where(ok, 1 / v, 0.0); p += w; s += np.where(ok, w * m, 0.0)
    out["R1+R3"] = (np.where(p > 0, s / np.where(p > 0, p, 1), np.nan), np.where(p > 0, 1 / np.where(p > 0, p, 1), np.inf), p > 0)
    # Pooled with the prior (Prop 6.3 inside Lemma 8.1's sum)
    p2 = p + 1 / S.SB**2; s2 = s + S.M / S.SB**2
    out["R1+R2+R3"] = (s2 / p2, 1 / p2, p > 0)
    return out


def q_two(m_a, v_a, m_b, v_b):
    """Thm 8.4 with K = 2 groups: Cochran's Q, chi-square on 1 df."""
    return (m_a - m_b) ** 2 / (v_a + v_b)
