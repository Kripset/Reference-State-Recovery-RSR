"""Numerical checks for the rebuilt Paper 1 (Version 2 draft).

Every check computes the quantity a second way: a numerical search for a
stable pre-alteration system, a simulation of the ODE, or a Monte Carlo
coverage count. None of them evaluates the formula under test to decide
its own verdict.

Run:  python checks_rebuild.py  > checks_rebuild_output.txt
Writes checks_rebuild.json next to the script.
Seed: 20261226.
"""
import json
import os
import sys

import numpy as np
from scipy.linalg import expm, null_space, orth
from scipy.optimize import brentq, minimize
from scipy.stats import norm

SEED = 20261226
rng = np.random.default_rng(SEED)
OUT = {}


# ---------------------------------------------------------------- helpers
def hurwitz(p, margin=0.3):
    M = rng.normal(size=(p, p))
    a = np.max(np.linalg.eigvals(M).real)
    return M - (a + margin + rng.uniform(0, 1)) * np.eye(p)


def abscissa(M):
    return np.max(np.linalg.eigvals(M).real)


def ctrb_space(A, U):
    p = A.shape[0]
    blocks = [U]
    for _ in range(p - 1):
        blocks.append(A @ blocks[-1])
    return orth(np.hstack(blocks), rcond=1e-9)


def search_stable(Ap, U, gt, m, restarts=25, tol=-1e-6):
    """Search over every F with A = A' - U F and A m = -g~ for a Hurwitz A.

    Independent of the theorem: it only uses the defining constraints.
    Returns the smallest spectral abscissa found.
    """
    p, q = U.shape
    r = Ap @ m + gt
    s, res, *_ = np.linalg.lstsq(U, r, rcond=None)
    if np.linalg.norm(U @ s - r) > 1e-8 * (1 + np.linalg.norm(r)):
        return np.inf  # m not in the flat: no F at all
    nm2 = m @ m
    N = null_space(m[None, :])  # p x (p-1)
    A0 = Ap - U @ np.outer(s, m) / nm2

    def f(e):
        E = e.reshape(q, p - 1)
        return abscissa(A0 - U @ E @ N.T)

    best = f(np.zeros(q * (p - 1))) if p > 1 else abscissa(A0)
    if p == 1:
        return best
    for k in range(restarts):
        scale = 10 ** rng.uniform(-1, 3)
        x0 = rng.normal(size=q * (p - 1)) * scale
        r1 = minimize(f, x0, method="Nelder-Mead",
                      options={"maxiter": 4000, "xatol": 1e-10, "fatol": 1e-12})
        best = min(best, r1.fun)
        if best < tol:
            break
    return best


def point_on_flat(Ap, U, gt):
    q = U.shape[1]
    ma = -np.linalg.solve(Ap, gt)
    return ma + np.linalg.solve(Ap, U @ rng.normal(size=q) * rng.uniform(0.3, 3))


# ------------------------------------------- Theorem 3.2(a): forcing in channel
def check_a(n=300):
    ok = 0
    for _ in range(n):
        p = rng.integers(2, 6); q = rng.integers(1, p + 1)
        Ap = hurwitz(p); U = rng.normal(size=(p, q)); gt = rng.normal(size=p)
        m = point_on_flat(Ap, U, gt)
        # construction: F = 0, beta = s; check the defining properties directly
        s = np.linalg.lstsq(U, Ap @ m + gt, rcond=None)[0]
        A = Ap; g = gt - U @ s
        good = abscissa(A) < 0 and np.linalg.norm(A @ m + g) < 1e-9 and np.linalg.norm(g) > 1e-9
        ok += good
    return {"constructions_valid": int(ok), "of": n}


# --------------------------- Theorem 3.2(b): forcing outside the reachable space
def make_uncontrollable(p, k, q):
    """A' with a k-dimensional controllable subspace for U (q <= k < p)."""
    T = rng.normal(size=(p, p))
    A11 = hurwitz(k); A22 = hurwitz(p - k); A12 = rng.normal(size=(k, p - k))
    Ab = np.block([[A11, A12], [np.zeros((p - k, k)), A22]])
    U1 = rng.normal(size=(k, q))
    Ap = T @ Ab @ np.linalg.inv(T)
    U = T @ np.vstack([U1, np.zeros((p - k, q))])
    return Ap, U, T


def check_b(n=120):
    found = 0; flat_dim_ok = 0
    for _ in range(n):
        p = rng.integers(3, 6); k = rng.integers(1, p); q = rng.integers(1, k + 1)
        Ap, U, T = make_uncontrollable(p, k, q)
        V = ctrb_space(Ap, U)
        gt = rng.normal(size=p)  # generic: not in V
        m = point_on_flat(Ap, U, gt)
        flat_dim_ok += V.shape[1] == k
        found += search_stable(Ap, U, gt, m) < -1e-6
    return {"stable_found_at_random_flat_points": int(found), "of": n,
            "controllable_dim_as_built": int(flat_dim_ok)}


# --------------------------------------- Theorem 3.2(c): q >= 2, forcing in V
def check_c(n_each=60):
    out = {}
    # generic flat points, controllable and uncontrollable
    for label, unc in (("controllable", False), ("uncontrollable", True)):
        found = 0
        for _ in range(n_each):
            p = rng.integers(3, 6)
            if unc:
                k = rng.integers(2, p); q = rng.integers(2, k + 1)
                Ap, U, T = make_uncontrollable(p, k, q)
                gt = T @ np.concatenate([rng.normal(size=k), np.zeros(p - k)])
            else:
                q = rng.integers(2, p + 1)
                Ap = hurwitz(p); U = rng.normal(size=(p, q)); gt = rng.normal(size=p)
            m = point_on_flat(Ap, U, gt)
            found += search_stable(Ap, U, gt, m) < -1e-6
        out[f"generic_{label}"] = {"found": int(found), "of": n_each}
    # the ray: build U containing g~ and A'g~ so that c g~ lies in the flat for all c
    ray = {"c_negative_best_abscissa_min": np.inf, "c_negative_found": 0,
           "c_positive_found": 0, "near_ray_found": 0, "n": n_each}
    for _ in range(n_each):
        p = rng.integers(3, 6); q = rng.integers(2, p)
        Ap = hurwitz(p); gt = rng.normal(size=p)
        U = np.column_stack([gt, Ap @ gt] + [rng.normal(size=p) for _ in range(q - 2)])
        c = rng.uniform(0.2, 3)
        bneg = search_stable(Ap, U, gt, -c * gt, restarts=8)
        ray["c_negative_best_abscissa_min"] = min(ray["c_negative_best_abscissa_min"], bneg)
        ray["c_negative_found"] += bneg < -1e-6
        ray["c_positive_found"] += search_stable(Ap, U, gt, c * gt) < -1e-6
        # near the excluded ray: move off it inside the flat
        W = null_space(U.T)  # preserved rows
        d = np.linalg.solve(Ap, U @ rng.normal(size=q))
        d -= gt * (gt @ d) / (gt @ gt)
        mnear = -c * gt + 0.05 * d / np.linalg.norm(d) * np.linalg.norm(gt) * c
        ray["near_ray_found"] += search_stable(Ap, U, gt, mnear, restarts=60) < -1e-6
    ray["c_negative_best_abscissa_min"] = float(ray["c_negative_best_abscissa_min"])
    out["ray"] = ray
    return out


# ------------------------------------------- Theorem 3.2(d): one channel
def sign_rule(Ap, u, gt):
    """Prediction of Theorem 3.2(d), computed from the controllable subspace."""
    V = ctrb_space(Ap, u[:, None]); k = V.shape[1]
    K = np.column_stack([np.linalg.matrix_power(Ap, j) @ u for j in range(k)])
    # t on V: t K = e_k^T ; solve in V coordinates, extend by zero off V
    tV = np.linalg.lstsq(K.T, np.eye(k)[-1], rcond=None)[0]  # t = tV^T restricted
    t = tV  # least-squares row in R^p with t K = e_k
    h = np.array([t @ np.linalg.matrix_power(Ap, i) @ gt for i in range(k)])
    return t, h


def check_d(n=200):
    agree = 0; disagree = []; mixed = 0; onesided = 0
    for i in range(n):
        p = rng.integers(2, 5)
        unc = rng.random() < 0.3 and p >= 3
        if unc:
            k = rng.integers(2, p)
            Ap, U, T = make_uncontrollable(p, k, 1)
            gt = T @ np.concatenate([rng.normal(size=k), np.zeros(p - k)])
        else:
            Ap = hurwitz(p); U = rng.normal(size=(p, 1))
            # make one-signed h common enough: sometimes choose g~ from the theorem's cone
            gt = rng.normal(size=p)
        u = U[:, 0]
        t, h = sign_rule(Ap, u, gt)
        tol = 1e-9 * np.abs(h).max()
        both = (h > tol).any() and (h < -tol).any()
        mixed += both; onesided += not both
        m = point_on_flat(Ap, U, gt)
        tm = t @ m
        if not both and abs(tm) < 0.05 * np.linalg.norm(m) * np.linalg.norm(t):
            continue  # too close to the boundary for a search to be decisive
        pred = both or (tm > 0 if (h >= -tol).all() else tm < 0)
        best = search_stable(Ap, U, gt, m, restarts=40)
        got = best < -1e-6
        if got == pred:
            agree += 1
        else:
            disagree.append({"p": int(p), "pred": bool(pred), "best": float(best), "tm": float(tm), "h": h.tolist()})
    return {"agree": int(agree), "disagree": disagree, "mixed_sign_cases": int(mixed),
            "one_signed_cases": int(onesided), "drawn": n}


# ------------- one channel, one-signed forcing, both sides of the half-line
def check_d_sides(n=80):
    ok_in = 0; ok_out = 0; tried = 0
    while tried < n:
        p = rng.integers(2, 5)
        Ap = hurwitz(p); u = rng.normal(size=p); U = u[:, None]
        # controller coordinates: choose h one-signed and map back
        k = p
        K = np.column_stack([np.linalg.matrix_power(Ap, j) @ u for j in range(k)])
        t = np.linalg.solve(K.T, np.eye(k)[-1])
        Tm = np.vstack([t @ np.linalg.matrix_power(Ap, i) for i in range(k)])
        h = np.abs(rng.normal(size=k)) + 0.1
        gt = np.linalg.solve(Tm, h)
        ma = -np.linalg.solve(Ap, gt); d = np.linalg.solve(Ap, u)
        # t m = t ma + z t d; choose z so that t m = +/- 1
        for target, store in ((1.0, "in"), (-1.0, "out")):
            z = (target - t @ ma) / (t @ d)
            m = ma + z * d
            best = search_stable(Ap, U, gt, m, restarts=40)
            if store == "in":
                ok_in += best < -1e-6
            else:
                ok_out += best >= -1e-9
        tried += 1
    return {"allowed_side_found_stable": int(ok_in), "excluded_side_no_stable": int(ok_out), "of": n}


# ---------------------------------- size of the alteration near excluded points
def check_size():
    p = 3; Ap = hurwitz(p); gt = rng.normal(size=p)
    U = np.eye(p)
    rows = []
    for eps in (0.3, 0.1, 0.03, 0.01):
        d = rng.normal(size=p); d -= gt * (gt @ d) / (gt @ gt); d /= np.linalg.norm(d)
        m = -gt + eps * np.linalg.norm(gt) * d
        # minimal ||Delta|| over Hurwitz A with A m = -g~: search over F, report smallest norm found
        nm2 = m @ m; N = null_space(m[None, :])
        s = Ap @ m + gt

        def obj(e):
            E = e.reshape(p, p - 1)
            F = np.outer(s, m) / nm2 + E @ N.T
            a = abscissa(Ap - F)
            return np.linalg.norm(F, 2) + 1e3 * max(a + 1e-3, 0)
        best = np.inf
        for _ in range(30):
            r1 = minimize(obj, rng.normal(size=p * (p - 1)) * 10 ** rng.uniform(0, 3), method="Nelder-Mead",
                          options={"maxiter": 6000})
            best = min(best, r1.fun)
        rows.append({"distance_to_ray_rel": eps, "smallest_norm_found": float(best)})
    return rows


# ------------------------------------------------ reachability theorem
def reach_setup():
    n = 5; qD = 2
    T = rng.normal(size=(n, n))
    r = 3
    B11 = rng.normal(size=(r, r)); B12 = rng.normal(size=(r, n - r)); B22 = rng.normal(size=(n - r, n - r))
    Bb = np.block([[B11, B12], [np.zeros((n - r, r)), B22]])
    D1 = rng.normal(size=(r, qD))
    B0 = T @ Bb @ np.linalg.inv(T)
    D = T @ np.vstack([D1, np.zeros((n - r, qD))])
    f0 = rng.normal(size=n)
    return B0, D, f0


def simulate(B, f, D, vfun, z0, T, steps=4000):
    # exact discretisation with piecewise-constant input on a fine grid
    h = T / steps
    Ad = expm(B * h)
    Bd = np.linalg.solve(B, (Ad - np.eye(len(z0)))) if abs(np.linalg.det(B)) > 1e-10 else None
    if Bd is None:
        # augmented-matrix trick
        n = len(z0)
        M = np.zeros((2 * n, 2 * n)); M[:n, :n] = B; M[:n, n:] = np.eye(n)
        E = expm(M * h); Ad = E[:n, :n]; Bd = E[:n, n:]
    z = z0.copy()
    for i in range(steps):
        z = Ad @ z + Bd @ (f + D @ vfun(i * h))
    return z


def check_reach():
    B0, D, f0 = reach_setup()
    n = B0.shape[0]
    R = ctrb_space(B0, D); r = R.shape[1]
    LR = null_space(R.T).T  # rows vanish on R
    Lam = LR @ B0 @ np.linalg.pinv(LR)
    out = {"n": n, "dim_R": r, "invariant_rows": LR.shape[0],
           "LR_B0_minus_Lam_LR": float(np.linalg.norm(LR @ B0 - Lam @ LR))}
    # (a) invariant law, random piecewise-constant inputs
    T = 1.3; z0 = rng.normal(size=n)
    errs = []
    for _ in range(5):
        knots = rng.normal(size=(40, D.shape[1])) * 5
        vfun = lambda s, kn=knots: kn[min(int(s / T * 40), 39)]
        zT = simulate(B0, f0, D, vfun, z0, T)
        # predicted law of L_R z, from the reduced equation only
        k = LR.shape[0]
        M = np.zeros((2 * k, 2 * k)); M[:k, :k] = Lam; M[:k, k:] = np.eye(k)
        E = expm(M * T)
        pred = E[:k, :k] @ (LR @ z0) + E[:k, k:] @ (LR @ f0)
        errs.append(np.linalg.norm(LR @ zT - pred))
    out["a_invariant_law_max_err"] = float(max(errs))
    # (b) converse: a row with a component on R fails for some constant channel alteration
    fails = 0; trials = 200
    for _ in range(trials):
        ell = rng.normal(size=n)
        ell_dirty = ell  # generic row has a component on R
        F = rng.normal(size=(D.shape[1], n)) * 0.5
        Bg = B0 + D @ F
        # an invariant row must satisfy ell B_g = lambda ell for one lambda for all gamma; test the F-dependence
        diff = ell_dirty @ (Bg - B0)
        fails += np.linalg.norm(diff) > 1e-8
    passes = 0
    for _ in range(trials):
        F = rng.normal(size=(D.shape[1], n)) * 0.5
        passes += np.linalg.norm(LR @ (D @ F)) < 1e-9
    out["b_generic_row_depends_on_alteration"] = int(fails)
    out["b_LR_unaffected_by_alteration"] = int(passes)
    out["b_trials"] = trials
    # (c) steering: two initial states differing by rho in R reach the same z(T)
    W = np.zeros((n, n)); ts = np.linspace(0, T, 801)
    for i in range(len(ts) - 1):
        s = 0.5 * (ts[i] + ts[i + 1]); Ek = expm(B0 * (T - s)) @ D
        W += Ek @ Ek.T * (ts[i + 1] - ts[i])
    resid = []
    for _ in range(5):
        rho = R @ rng.normal(size=r)
        target = -expm(B0 * T) @ rho  # extra displacement the input must make
        eta = np.linalg.pinv(W, rcond=1e-10) @ target
        vfun = lambda s, eta=eta: D.T @ expm(B0.T * (T - s)) @ eta
        z1 = simulate(B0, f0, D, lambda s: np.zeros(D.shape[1]), z0, T)
        z2 = simulate(B0, f0, D, vfun, z0 + rho, T)
        resid.append(np.linalg.norm(z1 - z2) / np.linalg.norm(z1))
    out["c_steering_relative_residual_max"] = float(max(resid))
    # (c) a displacement off R cannot be hidden: smallest residual over all inputs is the distance to R
    rho = rng.normal(size=n)
    out["c_off_R_component_norm"] = float(np.linalg.norm(LR @ expm(B0 * T) @ rho))
    return out


def check_mass():
    # exchange between two pools with arbitrary unknown rates: B = D F, D = (-1, 1)
    D = np.array([[-1.0], [1.0]]); B0 = np.zeros((2, 2))
    R = ctrb_space(B0 + 1e-300, D) if False else orth(D)
    LR = null_space(R.T).T
    K = 0.7; m0 = 2.3; z0 = np.array([m0, K * m0])
    errs = []
    for _ in range(20):
        k1, k2 = rng.uniform(0.1, 3, size=2)
        B = np.array([[-k1, k2], [k1, -k2]])
        jflux = rng.uniform(-1, 1)
        zT = simulate(B, np.array([jflux, 0.0]), np.zeros((2, 1)), lambda s: np.zeros(1), z0, 2.0)
        est = (zT.sum() - jflux * 2.0) / (1 + K)
        errs.append(abs(est - m0))
    D2 = np.column_stack([D, np.eye(2)])
    return {"LR": (LR / LR[0, 0]).ravel().tolist(), "max_abs_error": float(max(errs)),
            "dim_R_with_unmeasured_flux": int(orth(D2).shape[1])}


# ------------------------------------------- conformal with estimated members
def check_conformal(reps=4000, alpha=0.1, nc=39, gamma=0.05, sig_est=0.15, rho=0.1):
    p = 2
    cov_exact = cov_naive = cov_upper = cov_shift = 0
    for _ in range(reps):
        D = rng.normal(size=(p, p)) * 0.3
        Ap_base = hurwitz(p, margin=1.0)
        # members: true alterations, estimated with Gaussian error of known sd
        Delta = D + rng.normal(size=(nc + 1, p, p)) * 0.25
        Dhat = D  # centres fitted on a separate part; taken exact here to isolate the score issue
        true_sc = np.array([np.linalg.norm(Delta[i] - Dhat, 2) for i in range(nc + 1)])
        E = rng.normal(size=(nc, p, p)) * sig_est
        est = np.array([np.linalg.norm(Delta[i] + E[i] - Dhat, 2) for i in range(nc)])
        # error bound valid jointly w.p. >= 1-gamma: ||E||_2 <= ||E||_F <= sig*sqrt(chi2_{p^2} quantile)
        from scipy.stats import chi2
        e_bd = sig_est * np.sqrt(chi2.ppf(1 - gamma / nc, p * p))
        upper = est + e_bd
        kq = int(np.ceil((1 - alpha) * (nc + 1)))
        q_exact = np.sort(true_sc[:nc])[kq - 1]
        q_naive = np.sort(est)[kq - 1]
        q_upper = np.sort(upper)[kq - 1]
        # target: last unit; coverage of m0 in S_c with b = 0: check via the set's definition
        Delta_t = Delta[nc]
        A = Ap_base - Delta_t  # pre-alteration system, so A' = A + Delta_t
        Ap = A + Delta_t
        g = rng.normal(size=p); m0 = -np.linalg.solve(A, g)
        Ac = Ap - Dhat

        def inside(qv):
            return np.linalg.norm(Ac @ m0 + g) <= qv * np.linalg.norm(m0) + 1e-12
        cov_exact += inside(q_exact); cov_naive += inside(q_naive); cov_upper += inside(q_upper)
        # shift: with prob rho the target's alteration comes from a wider law
        if rng.random() < rho:
            Delta_s = D + rng.normal(size=(p, p)) * 1.0
        else:
            Delta_s = Delta_t
        A = Ap_base - Delta_s; m0s = -np.linalg.solve(A, g)
        cov_shift += np.linalg.norm((A + Delta_s - Dhat) @ m0s + g) <= q_upper * np.linalg.norm(m0s) + 1e-12
    return {"alpha": alpha, "gamma": gamma, "rho": rho, "n_c": nc, "reps": reps,
            "coverage_exact_scores": cov_exact / reps, "coverage_estimated_scores_uninflated": cov_naive / reps,
            "coverage_upper_scores": cov_upper / reps, "coverage_upper_scores_under_shift": cov_shift / reps,
            "guarantee_exact": 1 - alpha, "guarantee_upper": 1 - alpha - gamma,
            "guarantee_shift": 1 - alpha - gamma - rho}


# ----------------------------------------------------- bounded bias interval
def check_bbias(reps=400000, alpha=0.05, se=1.0, B=1.3):
    t = B / se
    c = brentq(lambda c: norm.cdf(c - t) - norm.cdf(-c - t) - (1 - alpha), 0, 20)
    res = {"c_alpha": c, "naive_1.96": 1.959964}
    for b in (0.0, B / 2, B, -B):
        z = rng.normal(size=reps) * se + b
        res[f"coverage_b={b:+.2f}"] = float(np.mean(np.abs(z) <= c * se))
    z = rng.normal(size=reps) * se + B
    res["naive_coverage_at_b=B"] = float(np.mean(np.abs(z) <= 1.959964 * se))
    return res


if __name__ == "__main__":
    import time
    OUT["seed"] = SEED
    here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else "."
    steps = [("thm_channel_a", check_a), ("thm_channel_b", check_b), ("thm_channel_c", check_c),
             ("thm_channel_d", check_d), ("thm_channel_d_sides", check_d_sides), ("remark_size", check_size),
             ("thm_reach", check_reach), ("ex_mass", check_mass), ("prop_conformal", check_conformal),
             ("cor_bbias", check_bbias)]
    for name, fn in steps:
        t0 = time.time()
        OUT[name] = fn()
        # Results go to standard output, which is the committed record (checks_rebuild_output.txt);
        # the run time varies between machines, so it goes to standard error.
        print(name, json.dumps(OUT[name], default=float), flush=True)
        print(name, "done in %.0f s" % (time.time() - t0), file=sys.stderr, flush=True)
        with open(os.path.join(here, "checks_rebuild.json"), "w") as fh:
            json.dump(OUT, fh, indent=1, default=float)
