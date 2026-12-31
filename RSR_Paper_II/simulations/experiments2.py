"""
Second batch of numerical illustrations (see experiments.py for the first batch).

  E8   learned alteration class from an onset-spanning cohort (conformal quantiles), with a
       tolerance profile for rows that are nearly but not exactly preserved
  E9   parametric perturbation: dose-response of a restored loop identifies the reference row
  E10  reconstruction horizon: growth law rho(s), critical values, simulated set width,
       and estimation of the growth-law constants from a cohort
  E11  wearable window: variance of a time average of an Ornstein-Uhlenbeck record
  E12  sharp threshold: the bound set is bounded iff rho < smallest singular value
  Figures: concept diagram of the mathematical chain, schematic timeline
Run:  python3 experiments2.py OUTDIR
"""
import sys, json, time
import numpy as np
import cvxpy as cp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from scipy.optimize import minimize_scalar, curve_fit

import experiments as E
from experiments import (smin, hurwitz, make_ref, make_system, ellipsoid_params, width, log)

OUT = E.OUT
rng = np.random.default_rng(777001)
R2 = {}


# ------------------------------------------------------------------ E12 threshold
def experiment_threshold(n=600):
    ok_bounded = 0
    ok_ray = 0
    for _ in range(n):
        p = int(rng.integers(2, 6))
        A = make_ref(p)
        Ap = A + 0.05 * rng.normal(size=(p, p))
        if not hurwitz(Ap, 0.05):
            continue
        g = rng.normal(size=p)
        mh = -np.linalg.solve(Ap, g)
        U, s, Vt = np.linalg.svd(Ap)
        v = Vt[-1]
        if v @ mh < 0:
            v = -v
        rho_c = s[-1]
        # at rho = sigma_min the ray m = mh + t v stays in the set
        good = True
        for t in (1e1, 1e3, 1e5):
            m = mh + t * v
            if np.linalg.norm(Ap @ m + g) > rho_c * np.linalg.norm(m) * (1 + 1e-12):
                good = False
        ok_ray += good
        # just below the threshold the quadric matrix is positive definite
        Lam = Ap.T @ Ap - (0.999 * rho_c) ** 2 * np.eye(p)
        ok_bounded += bool(np.all(np.linalg.eigvalsh(Lam) > 0))
    R2["threshold"] = dict(systems=n, ray_present_at_rho_equals_sigma_min=ok_ray,
                           bounded_just_below=ok_bounded)
    log("threshold", R2["threshold"])


# ------------------------------------------------------------------ E11 wearable
def experiment_wearable(reps=4000, dt=0.02, tau=1.0, sigma=1.0, Ts=(0.5, 1, 2, 5, 10, 20)):
    a = np.exp(-dt / tau)
    s_ = sigma * np.sqrt(1 - a * a)
    emp, th = [], []
    for T in Ts:
        n = int(round(T / dt))
        x = rng.normal(size=reps) * sigma
        prev = x.copy()
        tot = np.zeros(reps)
        for _ in range(n):
            x = a * x + s_ * rng.normal(size=reps)
            tot += 0.5 * (prev + x) * dt
            prev = x
        m = tot / (n * dt)
        emp.append(float(m.var()))
        th.append(float(2 * sigma ** 2 * tau / T * (1 - tau / T * (1 - np.exp(-T / tau)))))
    R2["wearable"] = dict(T=list(Ts), empirical_variance=emp, formula=th,
                          max_rel_error=float(np.max(np.abs(np.array(emp) / np.array(th) - 1))), reps=reps)
    fig, ax = plt.subplots(figsize=(4.8, 3.4))
    Tg = np.logspace(-0.5, 1.5, 100)
    ax.plot(Tg, 2 * sigma ** 2 * tau / Tg * (1 - tau / Tg * (1 - np.exp(-Tg / tau))), color="#2b5d8f",
            label="formula")
    ax.plot(Ts, emp, "o", color="#c9722a", label="simulation (4000 records each)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("record length T (in correlation times)")
    ax.set_ylabel("variance of the time average\n(in units of the stationary variance)")
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_wearable.png", dpi=220); plt.close(fig)
    log("wearable", R2["wearable"])


# ------------------------------------------------------------------ E9 dose response
def experiment_dose(reps=500):
    K = 1.0
    doses = np.array([0.1, 0.3, 1, 3, 10]) * K
    a_true = np.array([0.6, -0.4, 0.3])
    sig = 0.03
    res = {}
    keep = None
    for phimax in (1.0, 0.8, 0.6):
        est = []
        ses = []
        for r in range(reps):
            Y = np.outer(a_true * phimax, doses / (K + doses)) + sig * rng.normal(size=(3, len(doses)))

            def sse(lk):
                phi = doses / (np.exp(lk) + doses)
                ah = Y @ phi / (phi @ phi)
                return ((Y - np.outer(ah, phi)) ** 2).sum()
            o = minimize_scalar(sse, bounds=(-4, 4), method="bounded")
            phi = doses / (np.exp(o.x) + doses)
            est.append(Y @ phi / (phi @ phi))
            sig_hat = np.sqrt(o.fun / (Y.size - 4))
            ses.append(sig_hat / np.sqrt(phi @ phi))
            if phimax == 1.0 and r == 0:
                keep = (Y, np.exp(o.x), est[-1])
        est = np.array(est)
        ses = np.array(ses)
        ratio = est / a_true
        # interval [a_hat, a_hat / phi_min] with an assumed lower bound phi_min = 0.6 on restoration,
        # widened by two standard errors of a_hat at each end
        lo = np.minimum(est, est / 0.6) - 2 * ses[:, None] * np.maximum(1, 1 / 0.6) * 0 - 2 * ses[:, None]
        hi = np.maximum(est, est / 0.6) + 2 * ses[:, None] / 0.6
        cover = np.mean((a_true >= lo) & (a_true <= hi))
        res[str(phimax)] = dict(median_ratio=[float(x) for x in np.median(ratio, axis=0)],
                                iqr_ratio=[[float(np.percentile(ratio[:, j], 25)), float(np.percentile(ratio[:, j], 75))]
                                           for j in range(3)],
                                coverage_of_interval_with_phi_min_0p6=float(cover))
        log("dose", phimax, res[str(phimax)])
    R2["dose"] = dict(reps=reps, noise_sd=sig, doses=doses.tolist(), by_phimax=res)
    Y, Kh, ah = keep
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3))
    dd = np.logspace(-1.3, 1.3, 100)
    cols = ["#2b5d8f", "#c9722a", "#4c9a2a"]
    for j in range(3):
        axs[0].plot(doses, Y[j], "o", color=cols[j], ms=4)
        axs[0].plot(dd, ah[j] * dd / (Kh + dd), color=cols[j], lw=1.2)
        axs[0].axhline(a_true[j], color=cols[j], ls=":", lw=0.9)
    axs[0].set_xscale("log")
    axs[0].set_xlabel("dose (units of the half-restoring dose)")
    axs[0].set_ylabel("change in the row entry from its altered value")
    axs[0].set_title("one simulated experiment, full restoration", fontsize=8)
    ph = [1.0, 0.8, 0.6]
    for j in range(3):
        axs[1].plot(ph, [res[str(x)]["median_ratio"][j] for x in ph], "o-", color=cols[j], label=f"entry {j+1}")
    axs[1].plot([0.55, 1.05], [0.55, 1.05], color="#777", ls="--", lw=0.8)
    axs[1].set_xlabel("maximum restoration achieved by the manipulation")
    axs[1].set_ylabel("recovered / true reference-row change\n(median)")
    axs[1].legend(frameon=False, fontsize=7)
    for a in axs:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_dose.png", dpi=220); plt.close(fig)


# ------------------------------------------------------------------ E8 learned class
def make_person(p, scenario):
    A = make_ref(p)
    rho_i = rng.uniform(0.15, 0.4) * smin(A)
    while True:
        D = rng.normal(size=(p, p))
        D[0, :] = 0
        D[1, :] = 0
        D *= rho_i / np.linalg.norm(D, 2)
        if scenario == "weak":
            w = rng.normal(size=p)
            D[1, :] = 0.02 * rho_i * w / np.linalg.norm(w)
        Ap = A + D
        if hurwitz(Ap, 0.05) and np.linalg.norm(D, 2) < 0.95 * smin(Ap):
            break
    g = rng.normal(size=p)
    return dict(A=A, D=D, Ap=Ap, g=g, m0=-np.linalg.solve(A, g), mhat=-np.linalg.solve(Ap, g), p=p)


def experiment_learned(ns=(50, 100, 200, 400), alpha=0.1, p=4, n_test=300, sigma_E=0.01, reps=12):
    out = {}
    for scenario in ("clean", "weak"):
        test = [make_person(p, scenario) for _ in range(n_test)]
        for n in ns:
            cov_strict, cov_tol, bounded_frac = [], [], []
            rows_ok = []
            for _ in range(reps):
                coh = [make_person(p, scenario) for _ in range(n)]
                Dh = [c["D"] + sigma_E * rng.normal(size=(p, p)) for c in coh]
                rho_hat_all = np.array([np.linalg.norm(d, 2) for d in Dh])
                rown = np.array([np.linalg.norm(d, axis=1) for d in Dh])  # n x p
                a_rho = alpha / 2
                a_row = alpha / (2 * p)
                k_rho = int(np.ceil((1 - a_rho) * (n + 1)))
                k_row = int(np.ceil((1 - a_row) * (n + 1)))
                if k_rho > n or k_row > n:
                    continue
                rho_hat = np.sort(rho_hat_all)[k_rho - 1]
                t_hat = np.sort(rown, axis=0)[k_row - 1, :]
                thr = sigma_E * (np.sqrt(p) + np.sqrt(2 * np.log(100 * n * p)))
                preserved = t_hat <= thr
                rows_ok.append(bool(preserved[0] and preserved[1] and not preserved[2] and not preserved[3]))
                cs = ct = 0
                nb = 0
                for t_ in test:
                    r = t_["Ap"] @ t_["m0"] + t_["g"]
                    mn = np.linalg.norm(t_["m0"])
                    inside_rho = np.linalg.norm(r) <= rho_hat * mn
                    strict = inside_rho and all(abs(r[i]) <= 1e-9 for i in range(p) if preserved[i])
                    tol = inside_rho and bool(np.all(np.abs(r) <= t_hat * mn))
                    cs += strict
                    ct += tol
                    nb += rho_hat < smin(t_["Ap"])
                cov_strict.append(cs / n_test)
                cov_tol.append(ct / n_test)
                bounded_frac.append(nb / n_test)
            out[f"{scenario}_{n}"] = dict(coverage_strict=float(np.mean(cov_strict)) if cov_strict else None,
                                           coverage_tolerant=float(np.mean(cov_tol)) if cov_tol else None,
                                           coverage_tolerant_min=float(np.min(cov_tol)) if cov_tol else None,
                                           frac_bounded=float(np.mean(bounded_frac)) if bounded_frac else None,
                                           rows_identified_exactly=float(np.mean(rows_ok)) if rows_ok else None)
            log("learned", scenario, n, out[f"{scenario}_{n}"])
    R2["learned"] = dict(alpha=alpha, p=p, n_test=n_test, sigma_E=sigma_E, reps=reps, results=out)
    # widths: tolerant (convex outer) set vs oracle set for the clean scenario, n=200
    ratios = []
    for _ in range(25):
        coh = [make_person(p, "clean") for _ in range(200)]
        Dh = [c["D"] + sigma_E * rng.normal(size=(p, p)) for c in coh]
        rho_hat = np.sort([np.linalg.norm(d, 2) for d in Dh])[int(np.ceil((1 - alpha / 2) * 201)) - 1]
        rown = np.array([np.linalg.norm(d, axis=1) for d in Dh])
        t_hat = np.sort(rown, axis=0)[int(np.ceil((1 - alpha / (2 * p)) * 201)) - 1, :]
        t_ = make_person(p, "clean")
        if rho_hat >= 0.9 * smin(t_["Ap"]):
            continue
        S = dict(Ap=t_["Ap"], g=t_["g"], rho=float(rho_hat), p=p, mhat=t_["mhat"])
        w = rng.normal(size=p); w /= np.linalg.norm(w)
        xi = rho_hat / smin(t_["Ap"])
        M = np.linalg.norm(t_["mhat"]) / (1 - xi)
        y0, nu, L = ellipsoid_params(S)
        m = cp.Variable(p)
        cons = [cp.norm(L @ (m - y0)) <= nu] + [cp.abs(t_["Ap"][i] @ m + t_["g"][i]) <= t_hat[i] * M for i in range(p)]
        lo = cp.Problem(cp.Minimize(w @ m), cons); lo.solve(solver=cp.CLARABEL)
        hi = cp.Problem(cp.Maximize(w @ m), cons); hi.solve(solver=cp.CLARABEL)
        wl = hi.value - lo.value
        # oracle: true preserved rows and true norm
        So = dict(Ap=t_["Ap"], g=t_["g"], rho=float(np.linalg.norm(t_["D"], 2)), p=p, mhat=t_["mhat"])
        wo = width(So, w, rows=(0, 1))[0]
        w_bound = width(S, w)[0]
        ratios.append((wl / wo, wl / w_bound))
    ratios = np.array(ratios)
    R2["learned"]["width_ratio_learned_to_oracle_median"] = float(np.median(ratios[:, 0]))
    R2["learned"]["width_ratio_learned_to_boundonly_median"] = float(np.median(ratios[:, 1]))
    R2["learned"]["width_cases"] = int(len(ratios))
    # figure: coverage at the largest cohort, by scenario and by class type
    nbig = max(n for n in ns if out[f"clean_{n}"]["coverage_tolerant"] is not None)
    labs = ["rows exactly\npreserved\n(clean cohort)", "tolerance\nprofile\n(clean cohort)",
            "rows exactly\npreserved\n(weak change)", "tolerance\nprofile\n(weak change)"]
    vals = [out[f"clean_{nbig}"]["coverage_strict"], out[f"clean_{nbig}"]["coverage_tolerant"],
            out[f"weak_{nbig}"]["coverage_strict"], out[f"weak_{nbig}"]["coverage_tolerant"]]
    fig, ax = plt.subplots(figsize=(5.4, 3.5))
    ax.bar(range(4), vals, color=["#9db8d6", "#5d8bc0", "#f0c08f", "#c9722a"], edgecolor="#333", width=0.6)
    ax.axhline(1 - alpha, color="#555", lw=0.9, ls=":")
    ax.text(3.45, 1 - alpha - 0.07, "target 1 - alpha", fontsize=7, color="#555", ha="right")
    for i, v in enumerate(vals):
        ax.text(i, v + 0.02, f"{v:.3f}", ha="center", fontsize=8)
    ax.set_xticks(range(4)); ax.set_xticklabels(labs, fontsize=7)
    ax.set_ylabel("coverage of the reference in new patients")
    ax.set_ylim(0, 1.12)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_learned.png", dpi=220); plt.close(fig)


# ------------------------------------------------------------------ E10 horizon
def rho_law(s, rinf, theta, alpha):
    return rinf * (1 - np.exp(-(np.maximum(s, 0) / theta) ** alpha))


def experiment_horizon():
    p = 4
    # reference system, preserved rows 0,1, growth direction fixed
    while True:
        A = make_ref(p)
        sm = smin(A)
        Dinf = rng.normal(size=(p, p)); Dinf[0, :] = 0; Dinf[1, :] = 0
        rinf = 0.8 * sm
        Dinf *= rinf / np.linalg.norm(Dinf, 2)
        if all(hurwitz(A + f * Dinf, 0.02) for f in np.linspace(0, 1, 21)):
            break
    g = rng.normal(size=p)
    w = rng.normal(size=p); w /= np.linalg.norm(w)
    theta = 12.0
    tau_tol = 0.5 * np.linalg.norm(-np.linalg.solve(A, g))
    s_grid = np.linspace(0, 45, 91)
    laws = {0.5: "#4c9a2a", 1.0: "#2b5d8f", 2.0: "#c9722a"}
    res = {}
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.5))
    for al, col in laws.items():
        xi_l, B_l, W_l = [], [], []
        for s in s_grid:
            rho = float(rho_law(s, rinf, theta, al))
            Ap = A + (rho / rinf) * Dinf
            mh = -np.linalg.solve(Ap, g)
            xi = rho / smin(Ap)
            xi_l.append(xi)
            B_l.append(2 * xi * np.linalg.norm(mh) / (1 - xi) if xi < 1 else np.inf)
            if rho > 1e-9 and xi < 0.97 and al in (0.5, 1.0, 2.0):
                S = dict(Ap=Ap, g=g, rho=rho, p=p, mhat=mh)
                ww = width(S, w, rows=(0, 1))
                W_l.append(ww[0] if ww else np.nan)
            else:
                W_l.append(0.0 if rho <= 1e-9 else np.nan)
        xi_l, B_l, W_l = np.array(xi_l), np.array(B_l), np.array(W_l)
        axs[0].plot(s_grid, xi_l, color=col, label=f"exponent {al}")
        # numerical horizons
        def first_cross(arr, thr):
            idx = np.where(np.nan_to_num(arr, nan=np.inf) > thr)[0]
            return float(s_grid[idx[0]]) if len(idx) else None
        s_guar = first_cross(B_l, tau_tol)
        s_set = first_cross(W_l, tau_tol)
        # closed form from fixed sigma_min(A) and ||m0||
        m0n = np.linalg.norm(-np.linalg.solve(A, g))
        xi_star = tau_tol / (2 * m0n + tau_tol)
        rho_star = xi_star * sm      # Proposition 7(c): rho_tau = xi_tau * sigma, sigma fixed at sigma_min(A)
        s_formula = theta * (-np.log(1 - rho_star / rinf)) ** (1 / al) if rho_star < rinf else None
        # critical: rho = sigma_min(A')
        s_crit = first_cross(xi_l, 0.999)
        res[str(al)] = dict(s_guaranteed_numeric=s_guar, s_set_width_numeric=s_set, s_formula=s_formula,
                            s_xi_reaches_1=s_crit, xi_star=float(xi_star), rho_star_over_sigma_min=float(rho_star / sm))
        if al == 1.0:
            axs[1].plot(s_grid[1:], B_l[1:], color="#2b5d8f", label="guaranteed bound (exponent 1)")
            axs[1].plot(s_grid[1:], W_l[1:], color="#2b5d8f", ls="--", label="actual set width (exponent 1)")
        if al == 0.5:
            axs[1].plot(s_grid[1:], W_l[1:], color="#4c9a2a", ls="--", label="actual set width (exponent 0.5)")
        log("horizon", al, res[str(al)])
    # a large alteration whose rho_inf exceeds sigma_min: xi crosses the critical value 1
    for _try in range(400):
        A2 = make_ref(p)
        D2 = rng.normal(size=(p, p)); D2[0, :] = 0; D2[1, :] = 0
        r2inf = 1.5 * smin(A2)
        D2 *= r2inf / np.linalg.norm(D2, 2)
        if all(hurwitz(A2 + f * D2, 0.02) for f in np.linspace(0, 1, 41)):
            break
    xi2 = []
    for s in s_grid:
        rho = float(rho_law(s, r2inf, theta, 1.0))
        xi2.append(rho / smin(A2 + (rho / r2inf) * D2))
    xi2 = np.array(xi2)
    idx2 = np.where(xi2 >= 1.0)[0]
    res["large_alteration"] = dict(rho_inf_over_sigma_min=1.5, s_xi_reaches_1=float(s_grid[idx2[0]]) if len(idx2) else None)
    axs[0].plot(s_grid, xi2, color="k", ls="--", lw=1.0, label="large alteration (rho_inf = 1.5 sigma_min)")
    axs[0].axhline(1.0, color="k", lw=0.9)
    axs[0].text(30, 1.03, "xi = 1: set unbounded", fontsize=7)
    xs_ = res["1.0"]["xi_star"]
    axs[0].axhline(xs_ / (1.0), color="#999", lw=0.8, ls=":")
    axs[0].text(24, xs_ + 0.025, "xi* for the chosen tolerance", fontsize=7, color="#555")
    axs[0].set_ylim(0, 1.6)
    axs[0].set_xlabel("time since onset (years, illustrative units)")
    axs[0].set_ylabel("xi(s) = rho(s) / sigma_min(A'(s))")
    axs[0].legend(frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(0.02, 0.93))
    axs[1].axhline(tau_tol, color="#b30000", lw=1.0)
    axs[1].text(1, tau_tol * 1.08, "tolerance tau", fontsize=7, color="#b30000")
    axs[1].set_yscale("log")
    axs[1].set_ylim(1e-3, 30)
    axs[1].set_xlabel("time since onset (years, illustrative units)")
    axs[1].set_ylabel("width of the range of a\nfunctional of the reference")
    axs[1].legend(frameon=False, fontsize=6.5, loc="lower right")
    for a in axs:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_horizon.png", dpi=220); plt.close(fig)
    R2["horizon_sim"] = dict(rho_inf_over_sigma_min=0.8, theta=theta, tau_over_norm_m0=0.5, laws=res)

    # estimation of the constants from a cohort
    true = dict(rinf=0.8, theta=12.0, alpha=1.0)   # in units of sigma_min(A) = 1
    def sim_cohort(n, noise=0.08):
        s = rng.uniform(1, 35, size=n)
        rinf_i = true["rinf"] * np.exp(0.15 * rng.normal(size=n))
        r = rho_law(s, rinf_i, true["theta"], true["alpha"]) * np.exp(noise * rng.normal(size=n))
        return s, r
    def fit(s, r):
        f = lambda s_, rinf, th, al: np.log(rho_law(s_, rinf, th, al))
        popt, _ = curve_fit(f, s, np.log(r), p0=[0.7, 10.0, 1.0], bounds=([0.05, 1.0, 0.3], [3.0, 80.0, 3.0]), maxfev=4000)
        return popt
    def horizon(par, rho_star):
        rinf, th, al = par
        return th * (-np.log(1 - rho_star / rinf)) ** (1 / al) if rho_star < rinf else np.inf
    rho_star_units = 0.3        # rho* / sigma_min, an example tolerance
    s_true = horizon([true["rinf"], true["theta"], true["alpha"]], rho_star_units)
    errs = {}
    for n in (25, 50, 100, 200, 400):
        e = []
        for _ in range(200):
            s, r = sim_cohort(n)
            try:
                par = fit(s, r)
                h = horizon(par, rho_star_units)
                e.append(h / s_true - 1)
            except Exception:
                pass
        e = np.array(e)
        errs[n] = dict(median_abs_rel_error=float(np.median(np.abs(e))), q1=float(np.percentile(e, 25)),
                       q3=float(np.percentile(e, 75)), fits=int(len(e)))
        log("horizon est", n, errs[n])
    # single cohort with bootstrap interval
    s, r = sim_cohort(200)
    par = fit(s, r)
    boots = []
    for _ in range(300):
        idx = rng.integers(0, len(s), len(s))
        try:
            boots.append(horizon(fit(s[idx], r[idx]), rho_star_units))
        except Exception:
            pass
    boots = np.array(boots)
    ci = (float(np.percentile(boots, 5)), float(np.percentile(boots, 95)))
    R2["horizon_est"] = dict(true=true, s_true=float(s_true), rho_star_over_sigma_min=rho_star_units,
                             fitted=[float(x) for x in par], s_hat=float(horizon(par, rho_star_units)),
                             ci90=ci, by_n=errs)
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.3))
    ss = np.linspace(0, 40, 200)
    axs[0].plot(s, r, ".", color="#9db8d6", ms=4, label="cohort (n = 200, noisy)")
    axs[0].plot(ss, rho_law(ss, **true), color="k", lw=1.2, label="true law")
    axs[0].plot(ss, rho_law(ss, *par), color="#c9722a", lw=1.2, ls="--", label="fitted law")
    axs[0].axhline(rho_star_units, color="#b30000", lw=0.9)
    axs[0].text(1, rho_star_units + 0.02, "rho* (tolerance)", fontsize=7, color="#b30000")
    axs[0].axvspan(ci[0], ci[1], color="#b30000", alpha=0.12)
    axs[0].set_xlabel("time since onset (years, illustrative units)")
    axs[0].set_ylabel("rho / smallest singular value")
    axs[0].legend(frameon=False, fontsize=7)
    ns_ = list(errs.keys())
    axs[1].fill_between(ns_, [errs[n]["q1"] for n in ns_], [errs[n]["q3"] for n in ns_], color="#e3a65f", alpha=0.35)
    axs[1].plot(ns_, [errs[n]["q1"] * 0 + np.median([errs[n]["q1"], errs[n]["q3"]]) for n in ns_], color="#c9722a", marker="o")
    axs[1].axhline(0, color="#777", lw=0.8)
    axs[1].set_xscale("log")
    axs[1].set_xlabel("cohort size")
    axs[1].set_ylabel("relative error of the estimated horizon\n(interquartile range over 200 cohorts)")
    for a in axs:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_horizon_est.png", dpi=220); plt.close(fig)


# ------------------------------------------------------------------ concept diagram
def box(ax, x, y, w, h, text, fc="#eef3f9", ec="#2b5d8f", fs=7.6, bold=False):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.06", fc=fc, ec=ec, lw=1.1))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal",
            linespacing=1.25)


def arrow(ax, p1, p2, color="#444"):
    ax.add_patch(FancyArrowPatch(p1, p2, arrowstyle="-|>", mutation_scale=9, lw=1.0, color=color))


def concept_diagram():
    fig, ax = plt.subplots(figsize=(7.4, 5.0))
    ax.set_xlim(0, 10); ax.set_ylim(0, 7); ax.axis("off")
    box(ax, 0.2, 5.6, 2.9, 1.05, "Present data\nA', g, b identified\n(adapted regime)", fc="#f4f4f4", ec="#555")
    box(ax, 3.6, 5.6, 2.9, 1.05, "Residual field\nr(m) = A'm + g", fc="#eef3f9")
    box(ax, 7.0, 5.6, 2.8, 1.05, "Master identity\nr(m0) = Delta m0", fc="#eef3f9", bold=True)
    arrow(ax, (3.1, 6.12), (3.6, 6.12)); arrow(ax, (6.5, 6.12), (7.0, 6.12))
    # three points
    box(ax, 0.2, 3.95, 2.9, 1.05, "plug-in: r(m) = 0\n(computed intermediate)", fc="#f4f4f4", ec="#555")
    box(ax, 3.6, 3.95, 2.9, 1.05, "adapted: r(m) = -b\n(computed, a point)", fc="#f4f4f4", ec="#555")
    box(ax, 7.0, 3.95, 2.8, 1.05, "reference: r(m) in D m\n(unknown, a set)", fc="#fbe9e7", ec="#b30000", bold=True)
    arrow(ax, (1.65, 5.6), (1.65, 5.0)); arrow(ax, (5.05, 5.6), (5.05, 5.0)); arrow(ax, (8.4, 5.6), (8.4, 5.0))
    # channels (left two columns) feed the report (right column)
    box(ax, 0.2, 2.35, 6.3, 1.1,
        "Channels that limit the change (Delta)\npreserved rows, conservation laws, learned class,\ndish rows, dose-response of a restored loop",
        fc="#eaf4e4", ec="#4c9a2a")
    box(ax, 0.2, 0.55, 6.3, 1.1,
        "Channels that pin the level (m0)\nold values, wearable window,\ntwins and remission, population regions",
        fc="#fdf1e3", ec="#c9722a")
    box(ax, 7.0, 0.55, 2.8, 2.9,
        "Report\n\nreference set S\nits width\nchannels used\nevidence grades\nS from validated\nchannels alone\n\nhorizon: time at which\nthe width exceeds a\nclinical tolerance",
        fc="#e8e8f4", ec="#3b3b8f", bold=False, fs=7.2)
    arrow(ax, (8.4, 3.95), (8.4, 3.45))
    arrow(ax, (6.5, 2.9), (7.0, 2.9), color="#4c9a2a")
    arrow(ax, (6.5, 1.1), (7.0, 1.1), color="#c9722a")
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_chain.png", dpi=220); plt.close(fig)


# ------------------------------------------------------------------ timeline schematic
def timeline():
    t = np.linspace(0, 60, 400)
    t_o = 35
    ref = 100 + 0.25 * (t - 20)                       # counterfactual: slow age drift (schematic)
    s = np.maximum(t - t_o, 0)
    adapted = ref + 22 * (1 - np.exp(-s / 12))
    fig, ax = plt.subplots(figsize=(7.4, 3.9))
    ax.plot(t, ref, color="#666", ls="--", lw=1.4, label="counterfactual baseline (unobserved)")
    ax.plot(t, adapted, color="#2b5d8f", lw=1.8, label="adapted baseline (observed after onset)")
    ax.axvline(t_o, color="#999", lw=0.8, ls=":")
    ax.text(t_o + 0.5, 82, "onset", fontsize=7, color="#555")
    # wearable window
    ax.axvspan(18, 30, color="#fdf1e3", alpha=0.9)
    ax.text(18.5, 84, "wearable\nwindow", fontsize=7, color="#c9722a")
    # old record
    ax.plot([24], [ref[np.argmin(abs(t - 24))]], "o", color="#c9722a", ms=6)
    ax.text(24.4, 107.5, "old record", fontsize=7, color="#c9722a")
    # present set
    tn = 58
    r_now = ref[np.argmin(abs(t - tn))]
    ax.plot([tn, tn], [r_now - 4.5, r_now + 4.5], color="#b30000", lw=5, solid_capstyle="round")
    ax.text(tn + 0.2, r_now - 14, "reference set\nat present", fontsize=7, color="#b30000", ha="center")
    # earlier set (smaller)
    ts = 45
    r_s = ref[np.argmin(abs(t - ts))]
    ax.plot([ts, ts], [r_s - 2.2, r_s + 2.2], color="#b30000", lw=5, alpha=0.45, solid_capstyle="round")
    ax.text(ts - 0.8, r_s - 9, "earlier\n(narrower)", fontsize=6.5, color="#b30000", ha="right")
    ax.axvline(51, color="#3b3b8f", lw=0.9, ls="--")
    ax.text(51.3, 128, "horizon", fontsize=7, color="#3b3b8f")
    ax.set_xlabel("age or time (schematic units)")
    ax.set_ylabel("physiological level (schematic)")
    ax.set_xlim(0, 62); ax.set_ylim(78, 135)
    ax.legend(frameon=False, fontsize=7, loc="upper left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(f"{OUT}/fig_timeline.png", dpi=220); plt.close(fig)


if __name__ == "__main__":
    concept_diagram()
    timeline()
    experiment_threshold()
    experiment_wearable()
    experiment_dose()
    experiment_horizon()
    experiment_learned()
    with open(f"{OUT}/results2.json", "w") as f:
        json.dump(R2, f, indent=2)
    log("part 2 done")
