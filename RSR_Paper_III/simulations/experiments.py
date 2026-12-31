"""
Numerical illustrations for the reference-state recovery paper.

Setting (linear stationary level): reference system A m0 + g = 0, altered system
A' = A + Delta, data identify A' and g.  Residual field r(m) = A' m + g.
Reference set under alteration class D:  S(D) = { m : r(m) in D m }.

Experiments
  E0  geometry figure for a two-variable illustrative system
  E2  attainment check of Result (rank-one construction), stability fraction
  E1  evidence ladder: set width as evidence channels are added
  E4  value of choosing the measured component by design
  E6  inverse design: width against tolerance of an old-value channel
  E3  precise-and-wrong: a false preserved-row assumption, and conflict detection
  E5  coverage of the regression-shaped sets (Hotelling form), fixed design
  E7  three disease stages: reference curve indexed by onset time

Run:  python3 experiments.py OUTDIR
"""
import sys, json, time
import numpy as np
import scipy.linalg as sla
import cvxpy as cp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1] if len(sys.argv) > 1 else "."
rng = np.random.default_rng(20261126)
RES = {}
T0 = time.time()


def log(*a):
    print(f"[{time.time()-T0:7.1f}s]", *a, flush=True)


def smin(M):
    return np.linalg.svd(M, compute_uv=False)[-1]


def hurwitz(M, margin=0.0):
    return bool(np.all(np.linalg.eigvals(M).real < -margin))


def stab_radius_complex(M, n=6000):
    """Complex stability radius of a Hurwitz matrix: min over w of smin(iwI - M) (grid)."""
    p = M.shape[0]
    ws = np.concatenate([[0.0], np.logspace(-3, 2, n)])
    best = np.inf
    for w in ws:
        s = smin(1j * w * np.eye(p) - M)
        if s < best:
            best = s
    return best


def make_ref(p):
    while True:
        A = -np.diag(rng.uniform(0.8, 1.6, size=p)) + rng.normal(size=(p, p)) * 0.35
        if hurwitz(A, 0.25):
            return A


def make_system(p, xi=0.4, preserved=(0, 1), viol_row=None, kappa=0.0):
    """Random reference system and an alteration with zero rows in `preserved`,
    spectral norm exactly rho = xi*smin(A) (or at most rho when a violating row is added)."""
    while True:
        A = make_ref(p)
        rho = xi * smin(A)
        D = rng.normal(size=(p, p))
        for r in preserved:
            D[r, :] = 0
        if viol_row is not None:
            D[viol_row, :] = 0
        if np.linalg.norm(D, 2) < 1e-9:
            continue
        D *= rho / np.linalg.norm(D, 2)
        if viol_row is not None:
            q = rng.normal(size=p)
            q *= kappa * rho / np.linalg.norm(q)
            D[viol_row, :] = q
            D /= (1 + kappa)  # keeps the spectral norm at most rho
        Ap = A + D
        if not hurwitz(Ap, 0.05) or rho >= smin(Ap):
            continue
        g = rng.normal(size=p)
        return dict(A=A, D=D, Ap=Ap, g=g, rho=rho, p=p,
                    m0=-np.linalg.solve(A, g), mhat=-np.linalg.solve(Ap, g))


def ellipsoid_params(S):
    Ap, rho, mh = S["Ap"], S["rho"], S["mhat"]
    Lam = Ap.T @ Ap - rho ** 2 * np.eye(S["p"])
    y0 = mh + rho ** 2 * np.linalg.solve(Lam, mh)
    nu2 = rho ** 2 * mh @ (Ap.T @ Ap) @ np.linalg.solve(Lam, mh)
    L = np.linalg.cholesky(Lam).T
    return y0, float(np.sqrt(nu2)), L


def build(S, m, rows=(), slabs=(), bound=True):
    y0, nu, L = ellipsoid_params(S)
    cons = []
    if bound:
        cons.append(cp.norm(L @ (m - y0)) <= nu)
    if rows:
        rr = list(rows)
        cons.append(S["Ap"][rr, :] @ m == -S["g"][rr])
    for (j, y, eps) in slabs:
        cons.append(cp.abs(m[j] - y) <= eps)
    return cons


def width(S, w, rows=(), slabs=(), bound=True):
    m = cp.Variable(S["p"])
    cons = build(S, m, rows, slabs, bound)
    lo = cp.Problem(cp.Minimize(w @ m), cons)
    lo.solve(solver=cp.CLARABEL)
    if lo.status not in ("optimal", "optimal_inaccurate"):
        return None
    hi = cp.Problem(cp.Maximize(w @ m), cons)
    hi.solve(solver=cp.CLARABEL)
    return float(hi.value - lo.value), float(lo.value), float(hi.value)


def dist_to_set(S, pt, rows=(), slabs=(), bound=True):
    m = cp.Variable(S["p"])
    prob = cp.Problem(cp.Minimize(cp.norm(m - pt)), build(S, m, rows, slabs, bound))
    prob.solve(solver=cp.CLARABEL)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        return None
    return float(prob.value)


# ---------------------------------------------------------------- E0 geometry
def experiment_geometry():
    Ap = np.array([[-1.0, 0.5], [-0.4, -0.8]])
    g = np.array([1.0, 0.6])
    b = np.zeros(2)   # no offset in the forcing (assumption A3)
    D = np.array([[0.0, 0.0], [0.15, -0.10]])
    A = Ap - D
    sm = smin(Ap)
    xi = 0.25
    rho = xi * sm
    S = dict(Ap=Ap, g=g, rho=rho, p=2)
    mhat = -np.linalg.solve(Ap, g)
    ma = -np.linalg.solve(Ap, g + b)
    m0 = -np.linalg.solve(A, g)
    S["mhat"] = mhat
    y0, nu, L = ellipsoid_params(S)
    th = np.linspace(0, 2 * np.pi, 400)
    Linv = np.linalg.inv(L)
    ell = (y0[:, None] + nu * Linv @ np.vstack([np.cos(th), np.sin(th)]))
    # constitutional line: row 0 of A' m = -g0
    xs = np.linspace(0.4, 1.7, 50)
    ys = (-g[0] - Ap[0, 0] * xs) / Ap[0, 1]
    eps = 0.06
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    ax.fill(ell[0], ell[1], color="#cfe0f3", alpha=0.8, label="bound set (norm bound on the change)")
    ax.plot(ell[0], ell[1], color="#2b5d8f", lw=1.2)
    ax.plot(xs, ys, color="#8a4b08", lw=1.6, label="constitutional set (preserved row)")
    # slab on component 2 (index 1)
    ax.axhspan(m0[1] - eps, m0[1] + eps, color="#d9d9d9", alpha=0.55, label="old-value channel (slab)")
    # intersection segment
    seg_m = cp.Variable(2)
    cons = build(S, seg_m, rows=(0,), slabs=[(1, m0[1], eps)])
    ends = []
    for sgn in (1, -1):
        pr = cp.Problem(cp.Minimize(sgn * seg_m[0]), cons)
        pr.solve(solver=cp.CLARABEL)
        ends.append(seg_m.value.copy())
    ax.plot([ends[0][0], ends[1][0]], [ends[0][1], ends[1][1]], color="#b30000", lw=4,
            solid_capstyle="round", label="set after all three")
    ax.scatter(*mhat, color="k", marker="s", zorder=5)
    ax.annotate("plug-in point (= adapted state)", mhat, textcoords="offset points", xytext=(6, -12), fontsize=8)
    ax.scatter(*m0, color="#b30000", marker="*", s=110, zorder=6)
    ax.annotate("reference (unknown)", m0, textcoords="offset points", xytext=(16, -22), fontsize=8, color="#b30000")
    ax.set_xlabel("state component 1")
    ax.set_ylabel("state component 2")
    ax.set_aspect("equal")
    ax.set_xlim(0.45, 1.75)
    ax.set_ylim(-0.45, 1.0)
    ax.legend(fontsize=7, loc="upper right", frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_geometry.png", dpi=220)
    plt.close(fig)
    RES["geometry"] = dict(mhat=mhat.tolist(), ma=ma.tolist(), m0=m0.tolist(), rho=float(rho),
                           sigma_min=float(sm), xi=xi, norm_delta=float(np.linalg.norm(D, 2)),
                           r_C=float(stab_radius_complex(Ap, 3000)))
    log("geometry done", RES["geometry"])


# ---------------------------------------------------------------- E2 attainment
def experiment_attainment(n_sys=250, n_pts=120):
    tot = 0
    max_res = 0.0
    max_rows = 0.0
    max_norm_excess = 0.0
    n_hurwitz = 0
    n_below = 0
    n_hurwitz_below = 0
    for _ in range(n_sys):
        p = int(rng.integers(2, 6))
        nr = int(rng.integers(1, p))
        rows = tuple(sorted(rng.choice(p, size=nr, replace=False).tolist()))
        S = make_system(p, xi=float(rng.uniform(0.15, 0.6)), preserved=rows)
        Ap, g, rho, mh = S["Ap"], S["g"], S["rho"], S["mhat"]
        rC = stab_radius_complex(Ap, 1500)
        N = sla.null_space(Ap[list(rows), :])
        for _ in range(n_pts):
            s = rng.normal(size=N.shape[1])
            s /= np.linalg.norm(s)
            Ns = N @ s
            a = np.linalg.norm(Ap @ Ns) ** 2 - rho ** 2 * (Ns @ Ns)
            bb = -2 * rho ** 2 * (mh @ Ns)
            c = -rho ** 2 * (mh @ mh)
            roots = np.roots([a, bb, c]) if abs(a) > 1e-12 else np.array([-c / bb])
            roots = roots[np.isreal(roots)].real
            tpos = roots[roots > 0]
            if len(tpos) == 0:
                continue
            t = tpos.min() * (1.0 if rng.random() < 0.6 else rng.uniform(0, 1))
            m = mh + t * Ns
            r = Ap @ m + g
            Dm = np.outer(r, m) / (m @ m)
            A_new = Ap - Dm
            max_res = max(max_res, np.linalg.norm(A_new @ m + g))
            max_rows = max(max_rows, np.abs(Dm[list(rows), :]).max())
            max_norm_excess = max(max_norm_excess, np.linalg.norm(Dm, 2) - rho)
            h = hurwitz(A_new)
            tot += 1
            n_hurwitz += h
            if rho < rC:
                n_below += 1
                n_hurwitz_below += h
    RES["attainment"] = dict(points=tot, max_residual=float(max_res), max_abs_entry_in_preserved_rows=float(max_rows),
                             max_norm_excess_over_rho=float(max_norm_excess),
                             frac_hurwitz_all=n_hurwitz / tot,
                             points_with_rho_below_rC=n_below,
                             frac_hurwitz_when_rho_below_rC=(n_hurwitz_below / n_below if n_below else None))
    log("attainment", RES["attainment"])


# ---------------------------------------------------------------- E1, E4, E6
def experiment_ladder(N=200, p=4, eps_rel=0.05, eps_grid=(0.01, 0.02, 0.05, 0.1, 0.2, 0.4)):
    rows_true = (0, 1)
    W = {k: [] for k in ["R1", "R2", "R3", "R4_random", "R5_design", "naive", "oracle"]}
    ratio_curve = {e: [] for e in eps_grid}
    contain_fail = 0
    design_differs_from_naive = 0
    t_ev = time.time()
    for it in range(N):
        S = make_system(p, xi=0.4, preserved=rows_true)
        mh, m0 = S["mhat"], S["m0"]
        w = rng.normal(size=p)
        w /= np.linalg.norm(w)
        nm = np.linalg.norm(mh)
        eps = eps_rel * nm
        w1 = width(S, w)
        w2 = width(S, w, rows=(0,))
        w3 = width(S, w, rows=(0, 1))
        for (nm_, ww) in (("R1", w1), ("R2", w2), ("R3", w3)):
            lo, hi = ww[1], ww[2]
            if not (lo - 1e-6 <= w @ m0 <= hi + 1e-6):
                contain_fail += 1
        W["R1"].append(w1[0] / nm); W["R2"].append(w2[0] / nm); W["R3"].append(w3[0] / nm)
        u = rng.uniform(-1, 1)
        # random component
        jr = int(rng.integers(p))
        wr = width(S, w, rows=(0, 1), slabs=[(jr, m0[jr] + u * eps, eps)])
        W["R4_random"].append(wr[0] / nm)
        # design: choose j minimising worst-case width over a grid of possible y
        worst = []
        for j in range(p):
            e_j = np.zeros(p); e_j[j] = 1.0
            pj = width(S, e_j, rows=(0, 1))
            grid = np.linspace(pj[1], pj[2], 5)
            ws_ = []
            for y in grid:
                r_ = width(S, w, rows=(0, 1), slabs=[(j, y, eps)])
                ws_.append(r_[0] if r_ is not None else 0.0)
            worst.append(max(ws_))
        jd = int(np.argmin(worst))
        wd = width(S, w, rows=(0, 1), slabs=[(jd, m0[jd] + u * eps, eps)])
        W["R5_design"].append(wd[0] / nm)
        jn = int(np.argmax(np.abs(w)))
        if jn != jd:
            design_differs_from_naive += 1
        wn = width(S, w, rows=(0, 1), slabs=[(jn, m0[jn] + u * eps, eps)])
        W["naive"].append(wn[0] / nm)
        # oracle: best component after seeing the realised y (not available in practice)
        orc = []
        for j in range(p):
            r_ = width(S, w, rows=(0, 1), slabs=[(j, m0[j] + u * eps, eps)])
            orc.append(r_[0])
        W["oracle"].append(min(orc) / nm)
        # inverse-design curve at the designed component
        for e in eps_grid:
            ee = e * nm
            r_ = width(S, w, rows=(0, 1), slabs=[(jd, m0[jd] + u * ee, ee)])
            ratio_curve[e].append(r_[0] / w3[0])
        if (it + 1) % 25 == 0:
            log(f"ladder {it+1}/{N}")
    med = {k: float(np.median(v)) for k, v in W.items()}
    q1 = {k: float(np.percentile(v, 25)) for k, v in W.items()}
    q3 = {k: float(np.percentile(v, 75)) for k, v in W.items()}
    RES["ladder"] = dict(N=N, p=p, xi=0.4, eps_rel=eps_rel, median=med, q1=q1, q3=q3,
                         containment_failures=contain_fail,
                         design_differs_from_naive_frac=design_differs_from_naive / N,
                         mean_ratio_R4_to_R3=float(np.mean(np.array(W["R4_random"]) / np.array(W["R3"]))),
                         mean_ratio_R5_to_R3=float(np.mean(np.array(W["R5_design"]) / np.array(W["R3"]))),
                         mean_ratio_naive_to_R3=float(np.mean(np.array(W["naive"]) / np.array(W["R3"]))),
                         mean_ratio_oracle_to_R3=float(np.mean(np.array(W["oracle"]) / np.array(W["R3"]))),
                         median_ratio_R2_to_R1=float(np.median(np.array(W["R2"]) / np.array(W["R1"]))),
                         median_ratio_R3_to_R1=float(np.median(np.array(W["R3"]) / np.array(W["R1"]))))
    RES["design_curve"] = {str(e): dict(median=float(np.median(v)), q1=float(np.percentile(v, 25)),
                                        q3=float(np.percentile(v, 75))) for e, v in ratio_curve.items()}
    # figure: ladder
    labels = ["bound\nonly", "+1 preserved\nrow", "+2 preserved\nrows", "+1 old value\n(random comp.)", "+1 old value\n(designed comp.)"]
    data = [W["R1"], W["R2"], W["R3"], W["R4_random"], W["R5_design"]]
    fig, ax = plt.subplots(figsize=(6.4, 3.9))
    bp = ax.boxplot(data, tick_labels=labels, showfliers=False, patch_artist=True, widths=0.55)
    cols = ["#9db8d6", "#7fa3cc", "#5d8bc0", "#e3a65f", "#c9722a"]
    for patch, c in zip(bp["boxes"], cols):
        patch.set_facecolor(c); patch.set_edgecolor("#333")
    for med_ in bp["medians"]:
        med_.set_color("k")
    ax.set_yscale("log")
    ax.set_ylabel("width of the range of a functional\n(relative to norm of plug-in state)")
    ax.tick_params(axis="x", labelsize=7)
    ax.text(0.02, 0.03, "with no assumption on the change the range is unbounded", transform=ax.transAxes, fontsize=7.5, va="bottom")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_ladder.png", dpi=220)
    plt.close(fig)
    # figure: design curve
    xs = list(eps_grid)
    md = [RES["design_curve"][str(e)]["median"] for e in xs]
    lo_ = [RES["design_curve"][str(e)]["q1"] for e in xs]
    hi_ = [RES["design_curve"][str(e)]["q3"] for e in xs]
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    ax.fill_between(xs, lo_, hi_, color="#e3a65f", alpha=0.35, label="interquartile range")
    ax.plot(xs, md, color="#c9722a", marker="o", label="median")
    ax.set_xscale("log")
    ax.axhline(1.0, color="#666", lw=0.8, ls="--")
    ax.set_xlabel("tolerance of the old-value channel (relative to norm of plug-in state)")
    ax.set_ylabel("width after the channel / width before")
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_design.png", dpi=220)
    plt.close(fig)
    log("ladder", RES["ladder"])


# ---------------------------------------------------------------- E3
def experiment_wrong(N=120, p=4, kappas=(0.0, 0.05, 0.1, 0.2, 0.4, 0.8), eps_rel=0.05):
    out = {}
    for kap in kappas:
        empty = 0
        excl_noslab = 0
        miss_rel = []
        excl_given_nonempty = 0
        nonempty = 0
        miss_rel_slab = []
        widths_noslab = []
        for it in range(N):
            S = make_system(p, xi=0.4, preserved=(1, 2), viol_row=0, kappa=kap) if kap > 0 else \
                make_system(p, xi=0.4, preserved=(0, 1, 2))
            mh, m0 = S["mhat"], S["m0"]
            nm = np.linalg.norm(mh)
            w = rng.normal(size=p); w /= np.linalg.norm(w)
            rows = (0, 1, 2)
            wd = width(S, w, rows=rows)
            widths_noslab.append(wd[0] / nm)
            d0 = dist_to_set(S, m0, rows=rows)
            if d0 > 1e-6:
                excl_noslab += 1
                miss_rel.append(d0 / max(wd[0], 1e-12))
            eps = eps_rel * nm
            j = int(rng.integers(p))
            y = m0[j] + rng.uniform(-1, 1) * eps
            sl = [(j, y, eps)]
            ws = width(S, w, rows=rows, slabs=sl)
            if ws is None:
                empty += 1
            else:
                nonempty += 1
                d1 = dist_to_set(S, m0, rows=rows, slabs=sl)
                if d1 is not None and d1 > 1e-6:
                    excl_given_nonempty += 1
                    miss_rel_slab.append(d1 / max(ws[0], 1e-12))
        out[str(kap)] = dict(
            frac_excluded_without_slab=excl_noslab / N,
            median_miss_over_width_without_slab=float(np.median(miss_rel)) if miss_rel else 0.0,
            median_set_width_without_slab=float(np.median(widths_noslab)),
            frac_empty_with_true_slab=empty / N,
            frac_nonempty_but_excluding_m0=excl_given_nonempty / N,
            median_miss_over_width_with_slab=float(np.median(miss_rel_slab)) if miss_rel_slab else 0.0)
        log("wrong", kap, out[str(kap)])
    RES["wrong"] = dict(N=N, p=p, eps_rel=eps_rel, by_kappa=out)
    ks = list(kappas)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3))
    axs[0].plot(ks, [out[str(k)]["frac_empty_with_true_slab"] for k in ks], marker="o", color="#b30000",
                label="set empty (conflict detected)")
    axs[0].plot(ks, [out[str(k)]["frac_nonempty_but_excluding_m0"] for k in ks], marker="s", color="#2b5d8f",
                label="set non-empty but excludes the reference")
    axs[0].set_xlabel("violation of the preserved-row assumption\n(row norm of the change / bound)")
    axs[0].set_ylabel("fraction of cases")
    axs[0].legend(frameon=False, fontsize=7)
    axs[1].plot(ks[1:], [out[str(k)]["median_miss_over_width_without_slab"] for k in ks[1:]], marker="o", color="#8a4b08")
    axs[1].set_xlabel("violation of the preserved-row assumption")
    axs[1].set_ylabel("distance of the reference from the set\n(in units of the set's width)")
    for a in axs:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{OUT}/fig_wrong.png", dpi=220)
    plt.close(fig)


# ---------------------------------------------------------------- E5
def hotelling_check(p=3, n=60, reps=3000, alpha=0.05):
    from scipy.stats import f as fdist
    S = make_system(p, xi=0.4, preserved=())
    # rank-one alteration of norm rho aligned with a random direction
    A = S["A"]
    rho = S["rho"]
    u = rng.normal(size=p); u /= np.linalg.norm(u)
    v = rng.normal(size=p); v /= np.linalg.norm(v)
    while True:
        D = rho * np.outer(u, v)
        Ap = A + D
        if hurwitz(Ap, 0.05) and rho < smin(Ap):
            break
        v = rng.normal(size=p); v /= np.linalg.norm(v)
    g = S["g"]
    m0 = -np.linalg.solve(A, g)
    mh = -np.linalg.solve(Ap, g)
    X = mh[:, None] + rng.normal(size=(p, n))        # fixed design, centred at plug-in state
    Z = np.vstack([X, np.ones((1, n))])             # (p+1) x n
    Q = np.linalg.inv(Z @ Z.T)
    nu = n - p - 1
    Sigma = np.diag(rng.uniform(0.15, 0.3, size=p)) ** 2
    Lc = np.linalg.cholesky(Sigma)
    c_al = nu * p * fdist.ppf(1 - alpha, p, nu - p + 1) / (nu - p + 1)
    B_true = np.hstack([Ap, g[:, None]])
    cover_plug = 0
    cover_m0 = 0
    cover_m0_exact_ball = 0
    zeta = lambda m: np.concatenate([m, [1.0]])

    def min_over_ball(wv, P, R):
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

    for _ in range(reps):
        E = Lc @ rng.normal(size=(p, n))
        Y = B_true @ Z + E
        Bh = Y @ Z.T @ np.linalg.inv(Z @ Z.T)
        Res = Y - Bh @ Z
        Sh = Res @ Res.T / nu
        P = np.linalg.inv(Sh)
        # plug-in baseline
        z1 = zeta(mh)
        w1 = Bh @ z1
        if w1 @ P @ w1 <= c_al * (z1 @ Q @ z1):
            cover_plug += 1
        # reference with norm bound rho
        z0 = zeta(m0)
        w0 = Bh @ z0
        if min_over_ball(w0, P, rho * np.linalg.norm(m0)) <= c_al * (z0 @ Q @ z0):
            cover_m0 += 1
    RES["hotelling"] = dict(p=p, n=n, reps=reps, alpha=alpha,
                            coverage_plug_in=cover_plug / reps,
                            coverage_reference_with_bound=cover_m0 / reps)
    log("hotelling", RES["hotelling"])


# ---------------------------------------------------------------- E7
def three_stage(p=3):
    A = make_ref(p)
    g = rng.normal(size=p)
    Dstar = rng.normal(size=(p, p))
    Dstar *= 0.06 * smin(A) / np.linalg.norm(Dstar, 2)   # growth per unit time
    t_o = 0.0                                           # onset
    times = np.array([8.0, 11.0, 15.0])                 # observed at years since onset (illustrative)
    Aps = [A + (t - t_o) * Dstar for t in times]
    assert all(hurwitz(a) for a in Aps)
    # linearity test with two difference matrices
    D21 = Aps[1] - Aps[0]
    D31 = Aps[2] - Aps[0]
    prop_err = np.linalg.norm(D31 / (times[2] - times[0]) - D21 / (times[1] - times[0]))
    Dest = D21 / (times[1] - times[0])
    M = Aps[0] - times[0] * Dest
    m0 = -np.linalg.solve(A, g)
    curve = lambda tau: -np.linalg.solve(M + tau * Dest, g)
    err_at_true = np.linalg.norm(curve(t_o) - m0)
    mhat = -np.linalg.solve(Aps[0], g)
    # sensitivity to an onset error of +/- 20% of the time since onset at the first stage
    dt = 0.2 * (times[0] - t_o)
    spread = max(np.linalg.norm(curve(t_o + dt) - m0), np.linalg.norm(curve(t_o - dt) - m0))
    # compare with the bound set for the same stage: rho = ||Delta(t1)||
    rho1 = np.linalg.norm(times[0] * Dstar, 2)
    xi1 = rho1 / smin(Aps[0])
    ball_radius = xi1 * np.linalg.norm(mhat) / (1 - xi1)
    # two-stage case: only one difference matrix exists, nothing to test
    RES["three_stage"] = dict(p=p, times=times.tolist(), proportionality_error=float(prop_err),
                              curve_error_at_true_onset=float(err_at_true),
                              curve_spread_for_20pct_onset_error_rel=float(spread / np.linalg.norm(mhat)),
                              bound_set_radius_rel=float(ball_radius / np.linalg.norm(mhat)),
                              xi_at_first_stage=float(xi1))
    log("three stage", RES["three_stage"])


if __name__ == "__main__":
    experiment_geometry()
    experiment_attainment()
    hotelling_check()
    three_stage()
    experiment_ladder()
    experiment_wrong()
    with open(f"{OUT}/results.json", "w") as f:
        json.dump(RES, f, indent=2)
    log("all done")
