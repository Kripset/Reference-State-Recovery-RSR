"""Extra checks: (a) conflict detection against slab tolerance, (b) Hotelling-form coverage at larger noise."""
import sys, json
import numpy as np
import experiments as E
from experiments import make_system, width, smin, hurwitz, make_ref
from scipy.stats import f as fdist

OUT = E.OUT
rng = np.random.default_rng(31415)
R3 = {}

# (a) detection of a false preserved-row assumption by a true old-value slab
p = 4
det = {}
for kap in (0.2, 0.4, 0.8):
    for eps_rel in (0.05, 0.01, 0.002):
        empty = 0
        N = 150
        for _ in range(N):
            S = make_system(p, xi=0.4, preserved=(1, 2), viol_row=0, kappa=kap)
            mh, m0 = S["mhat"], S["m0"]
            nm = np.linalg.norm(mh)
            w = rng.normal(size=p); w /= np.linalg.norm(w)
            eps = eps_rel * nm
            j = int(rng.integers(p))
            y = m0[j] + rng.uniform(-1, 1) * eps
            r = width(S, w, rows=(0, 1, 2), slabs=[(j, y, eps)])
            empty += r is None
        det[f"kappa={kap},eps={eps_rel}"] = empty / N
R3["detection"] = det
print("detection", det, flush=True)

# (b) coverage at larger noise
def cover(noise_lo, noise_hi, p=3, n=40, reps=3000, alpha=0.05):
    S = make_system(p, xi=0.4, preserved=())
    A = S["A"]; rho = S["rho"]
    while True:
        u = rng.normal(size=p); u /= np.linalg.norm(u)
        v = rng.normal(size=p); v /= np.linalg.norm(v)
        D = rho * np.outer(u, v)
        Ap = A + D
        if hurwitz(Ap, 0.05) and rho < smin(Ap):
            break
    g = S["g"]
    m0 = -np.linalg.solve(A, g); mh = -np.linalg.solve(Ap, g)
    X = mh[:, None] + rng.normal(size=(p, n))
    Z = np.vstack([X, np.ones((1, n))])
    Q = np.linalg.inv(Z @ Z.T)
    nu = n - p - 1
    Sigma = np.diag(rng.uniform(noise_lo, noise_hi, size=p)) ** 2
    Lc = np.linalg.cholesky(Sigma)
    c_al = nu * p * fdist.ppf(1 - alpha, p, nu - p + 1) / (nu - p + 1)
    B_true = np.hstack([Ap, g[:, None]])
    zeta = lambda m: np.concatenate([m, [1.0]])

    def min_ball(wv, P, R):
        if np.linalg.norm(wv) <= R:
            return 0.0
        lo, hi = 0.0, 1e8
        for _ in range(200):
            lam = 0.5 * (lo + hi)
            uu = np.linalg.solve(P + lam * np.eye(len(wv)), P @ wv)
            if np.linalg.norm(uu) > R:
                lo = lam
            else:
                hi = lam
        uu = np.linalg.solve(P + hi * np.eye(len(wv)), P @ wv)
        d = wv - uu
        return float(d @ P @ d)
    cp_, cm = 0, 0
    for _ in range(reps):
        Y = B_true @ Z + Lc @ rng.normal(size=(p, n))
        Bh = Y @ Z.T @ np.linalg.inv(Z @ Z.T)
        Res = Y - Bh @ Z
        Sh = Res @ Res.T / nu
        P = np.linalg.inv(Sh)
        z1 = zeta(mh); w1 = Bh @ z1
        cp_ += w1 @ P @ w1 <= c_al * (z1 @ Q @ z1)
        z0 = zeta(m0); w0 = Bh @ z0
        cm += min_ball(w0, P, rho * np.linalg.norm(m0)) <= c_al * (z0 @ Q @ z0)
    return dict(noise=[noise_lo, noise_hi], plug_in=cp_ / reps, reference_with_bound=cm / reps,
                rho_norm_m0_over_noise=float(rho * np.linalg.norm(m0) / np.sqrt(np.mean(np.diag(Sigma)))))

R3["hotelling_noise"] = [cover(0.15, 0.3), cover(0.8, 1.2), cover(2.0, 3.0), cover(5.0, 8.0)]
print("hotelling", R3["hotelling_noise"], flush=True)
json.dump(R3, open(f"{OUT}/results3.json", "w"), indent=2)
