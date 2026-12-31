"""CA-125 screening against a woman's own baseline: ROCA-type rules vs RSR labels.

Simulation only. Parameters from the PLCO fit of the ROCA change-point model
reported in arXiv:1908.08093 (controls CN1: theta0 2.337, sd_b0 0.445, sd_xi 0.229;
cases CS2: gamma0 2.365/yr, sd_b1 1.423, rho -0.402, changepoint-to-diagnosis
N(1.054, 0.314) years). Subgroup baseline shifts from Pauler et al. 2001 (CEBP
10:489; African median 9.0 vs Caucasian 14.2 U/mL -> -0.456 log; prior non-ovarian
cancer 16.0 -> +0.119) and Barlow et al. 2024 (J Ovarian Res 17:173; Black median
10 vs White 12 -> -0.182).

Rules (all set to 1% false-positive rate per screen in the reference group):
  ST      population threshold on log CA-125
  PEB     own-baseline z-score, baseline = posterior from earlier screens with the
          population prior (Route 3 records + Route 2 prior, Paper 1 Prop 6.3)
  OWN     same but no prior (Route 3 alone); falls back to ST at the first screen
  ROCA    Bayes factor of change-point vs flat model, theta integrated over the
          population prior, tau uniform on a grid, gamma over its fitted law
  PEB-BA  PEB with a bias-aware margin for an unknown subgroup shift |b| <= B in the
          prior mean (Paper 1 Cor 8.10 applied to the prior's share of the baseline)
"""
import numpy as np, pandas as pd
from scipy.stats import norm

M, SB, SX = 2.337, 0.445, 0.229
G0, SG, RHO = 2.365, 1.423, -0.402
D_MU, D_SD = 1.054, 0.314
TIMES = np.arange(7.0)  # annual screens, years 0..6
ZC = norm.ppf(0.99)
SHIFTS = {"reference": 0.0, "Black (UK primary care)": np.log(10 / 12),
          "African (Pauler 2001)": np.log(9.0 / 14.2), "prior other cancer": np.log(16.0 / 14.2)}


def simulate(rng, n_h, n_c, shift):
    th_h = M + shift + SB * rng.standard_normal(n_h)
    y_h = th_h[:, None] + SX * rng.standard_normal((n_h, len(TIMES)))
    z1, z2 = rng.standard_normal(n_c), rng.standard_normal(n_c)
    th_c = M + shift + SB * z1
    g = np.maximum(G0 + SG * (RHO * z1 + np.sqrt(1 - RHO**2) * z2), 0.1)
    tau = rng.uniform(-1.5, TIMES[-1] + 0.5, n_c)
    dx = tau + np.maximum(D_MU + D_SD * rng.standard_normal(n_c), 0.2)
    mean = th_c[:, None] + g[:, None] * np.clip(TIMES[None, :] - tau[:, None], 0, None)
    y_c = mean + SX * rng.standard_normal((n_c, len(TIMES)))
    avail = TIMES[None, :] < dx[:, None]
    y_c = np.where(avail, y_c, np.nan)
    npre = (TIMES[None, :] < tau[:, None]).sum(1)
    return y_h, dict(y=y_c, tau=tau, dx=dx, g=g, npre=npre)


def peb_z(y, prior=True, B=0.0):
    """z at each screen against the baseline estimated from earlier screens."""
    n_w, K = y.shape
    z = np.full((n_w, K), np.nan)
    cs = np.zeros(n_w)
    for k in range(K):
        n = k
        if prior:
            prec = n / SX**2 + 1 / SB**2
            mu = (cs / SX**2 + M / SB**2) / prec
            w = (1 / SB**2) / prec
            sd = np.sqrt(1 / prec + SX**2)
            z[:, k] = (y[:, k] - mu - w * B) / sd
        else:
            if n == 0:
                z[:, k] = (y[:, k] - M) / np.sqrt(SB**2 + SX**2)
            else:
                z[:, k] = (y[:, k] - cs / n) / (SX * np.sqrt(1 + 1 / n))
        cs = cs + np.nan_to_num(y[:, k])
    return z


def roca_bf(y, chunk=20000):
    """log Bayes factor (change-point vs flat) at each screen, theta marginalised."""
    gq = np.linspace(0.05, 0.95, 10)
    ggrid = np.maximum(G0 + SG * norm.ppf(gq), 0.1)
    n_w, K = y.shape
    out = np.full((n_w, K), np.nan)
    for k in range(K):
        t = TIMES[: k + 1]
        taus = np.arange(-1.5, t[-1] + 1e-9, 0.1)
        X = np.clip(t[None, :] - taus[:, None], 0, None)          # (T, k+1)
        Mu = (ggrid[:, None, None] * X[None]).reshape(-1, k + 1)   # (G*T, k+1)
        c = SB**2 / (SX**2 + (k + 1) * SB**2)
        for s in range(0, n_w, chunk):
            r0 = y[s:s + chunk, : k + 1] - M
            ok = ~np.isnan(r0[:, -1])
            def Q(r):
                return ((r**2).sum(-1) - c * r.sum(-1) ** 2) / SX**2
            q0 = Q(r0)
            r1 = r0[:, None, :] - Mu[None]
            ll = -0.5 * (Q(r1) - q0[:, None])
            mx = ll.max(1)
            bf = mx + np.log(np.exp(ll - mx[:, None]).mean(1))
            out[s:s + chunk, k] = np.where(ok, bf, np.nan)
    return out


def first_alarm(score, thr):
    hit = score > thr
    any_ = hit.any(1)
    idx = np.where(any_, hit.argmax(1), -1)
    return any_, idx
