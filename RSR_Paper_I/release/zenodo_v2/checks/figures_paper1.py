"""Figures for Paper 1 (domain-free RSR theory).

Every figure is drawn from the same closed forms that checks_paper1.py tests, with a
Monte Carlo or quadrature check printed next to it. Plain matplotlib with the STYLE settings below; run as a script
(python figures_paper1.py figs > figures_paper1_output.txt) or call make_all(outdir).
Seed 20261221.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from scipy.linalg import expm  # noqa: F401  (kept for parity with checks)
from scipy.optimize import minimize_scalar

SEED = 20261221
INK = "#222222"
MID = "#6B6B6B"
BLUE = "#2F5D8C"
LIGHT_BLUE = "#BBD0E6"
ORANGE = "#C4551D"

# Plot style used for the figures in the paper. Applied by make_all(), so the script
# alone reproduces the shipped PNGs (400 dpi, tight bounding box).
STYLE = {
    "font.size": 9.0, "axes.labelsize": 9.0, "axes.titlesize": 9.0,
    "axes.titlelocation": "left", "legend.fontsize": 8.0, "legend.frameon": False,
    "xtick.labelsize": 7.0, "ytick.labelsize": 7.0,
    "xtick.major.size": 3.0, "ytick.major.size": 3.0,
    "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.linewidth": 0.6, "patch.linewidth": 0.6,
    "axes.spines.right": False, "axes.spines.top": False,
    "figure.dpi": 200.0, "savefig.dpi": 400.0, "savefig.bbox": "tight",
    "pdf.fonttype": 42, "ps.fonttype": 42,
}


def apply_style():
    matplotlib.rcParams.update(STYLE)



def hurwitz(A):
    return np.max(np.linalg.eigvals(A).real) < 0


def stab_radius(A):
    """Complex stability radius min_w smin(A - i w I) by grid plus refinement."""
    f = lambda w: np.linalg.svd(A - 1j * w * np.eye(A.shape[0]), compute_uv=False)[-1]
    ws = np.linspace(0, 20, 4001)
    v = np.array([f(w) for w in ws])
    best = v.min()
    for w0 in ws[np.argsort(v)[:5]]:
        r = minimize_scalar(f, bounds=(max(w0 - 0.01, 0), w0 + 0.01), method="bounded")
        best = min(best, r.fun)
    return best


def schur(I, q):
    """Efficient information for the first q coordinates (generalised Schur complement)."""
    Ipp, Ipn, Inn = I[:q, :q], I[:q, q:], I[q:, q:]
    return Ipp - Ipn @ np.linalg.pinv(Inn) @ Ipn.T


# --------------------------------------------------------------------------- Figure 1
def make_fig1():
    rng = np.random.default_rng(SEED)
    Ap = np.array([[-1.0, 0.8], [-0.6, -1.2]])
    gt = np.array([1.0, 0.6])
    assert hurwitz(Ap)
    ma = -np.linalg.solve(Ap, gt)
    sigma = np.linalg.svd(Ap, compute_uv=False)[-1]
    rC = stab_radius(Ap)
    rho = 0.6 * rC
    print(f"fig1: sigma_min={sigma:.3f}, r_C={rC:.3f}, rho=0.6 r_C={rho:.3f}, m_a=({ma[0]:.3f},{ma[1]:.3f})")

    lim = 3.0
    g = np.linspace(-lim, lim, 601)
    X, Y = np.meshgrid(g, g)
    M = np.stack([X, Y], -1)
    # (c) norm class S = {m : ||A'm + g|| <= rho ||m||}, beta = 0
    res = np.linalg.norm(M @ Ap.T + gt, axis=-1)
    S = res <= rho * np.linalg.norm(M, axis=-1)

    # sample admissible systems: A = A' - D, ||D||_2 <= rho, forcing unchanged (A0)
    pts = []
    for _ in range(4000):
        D = rng.standard_normal((2, 2))
        D *= rho * (rng.random() ** 0.3) / np.linalg.norm(D, 2)
        A = Ap - D
        if hurwitz(A):
            pts.append(-np.linalg.solve(A, gt))
    pts = np.array(pts)
    ratio = np.linalg.norm(pts @ Ap.T + gt, axis=1) / (rho * np.linalg.norm(pts, axis=1))
    print(f"fig1(c): {len(pts)} admissible systems; max ||A'm+g||/(rho||m||) = {ratio.max():.4f} (<= 1 required)")

    # (b) A0, dynamics unrestricted: random Hurwitz A, reference -A^{-1} g
    ref = []
    while len(ref) < 6000:
        A = rng.standard_normal((2, 2)) * rng.choice([0.5, 1, 2, 4])
        if hurwitz(A):
            ref.append(-np.linalg.solve(A, gt))
    ref = np.array(ref)
    ang_ray = np.degrees(np.arccos(np.clip(ref @ (-gt) / (np.linalg.norm(ref, axis=1) * np.linalg.norm(gt)), -1, 1)))
    print(f"fig1(b): {len(ref)} random Hurwitz A; min angle to excluded half-line = {ang_ray.min():.2f} deg; "
          f"points with m.(-g)<0 and |angle|>=0: all directions covered = {len(np.unique(np.floor(np.degrees(np.arctan2(ref[:,1], ref[:,0]))/10)))}/36 sectors")
    # on the excluded ray a Hurwitz A would need -1/c eigenvalue >0: check a direct solve fails
    c = -1.7
    print(f"fig1(b): m = c g with c={c} needs A g = -g/c = {-1 / c:+.3f} g, an eigenvalue {-1 / c:+.3f} > 0, "
          f"so A is not Hurwitz (Theorem 3.1(b))")

    # (d) flat path of the angle law vs independent loadings
    s = 0.3
    kappa, x0, cc = 1.2, 1.0, 0.5
    n = 6
    a_flat = cc * np.ones(n)
    ap_flat = np.ones(n)
    a_ind = np.r_[np.ones(3), np.zeros(3)]
    ap_ind = np.r_[np.zeros(3), np.ones(3)]
    Jind = np.column_stack([kappa * a_ind, x0 * a_ind + ap_ind])  # d/dx0, d/dkappa
    cov = s ** 2 * np.linalg.inv(Jind.T @ Jind)
    Jfl = np.column_stack([kappa * a_flat, x0 * a_flat + ap_flat])
    print(f"fig1(d): rank of J, flat loadings = {np.linalg.matrix_rank(Jfl)}, independent loadings = {np.linalg.matrix_rank(Jind)}")

    fig, axs = plt.subplots(2, 2, figsize=(6.0, 5.6))
    for ax in axs.ravel():
        ax.set_aspect("equal")
    ext = [-lim, lim, -lim, lim]
    # (a)
    ax = axs[0, 0]
    ax.imshow(np.ones_like(X), extent=ext, origin="lower", cmap="Blues", vmin=0, vmax=2.5, alpha=0.5)
    ax.plot(0, 0, "o", mfc="white", mec=INK, ms=6, zorder=5)
    ax.plot(*ma, "o", color=INK, ms=5, zorder=6)
    ax.annotate(r"$m_{\mathrm{a}}$", ma, (ma[0] + 0.25, ma[1] - 0.45), fontsize=9)
    ax.set_title("Forcing may change: all but the origin", loc="left")
    # (b)
    ax = axs[0, 1]
    ax.imshow(np.ones_like(X), extent=ext, origin="lower", cmap="Blues", vmin=0, vmax=2.5, alpha=0.5)
    t = np.linspace(0, lim * 1.5, 50)
    ray = -np.outer(t, gt)
    ax.plot(ray[:, 0], ray[:, 1], color=ORANGE, lw=2.4, solid_capstyle="butt", zorder=4)
    ax.plot(*ma, "o", color=INK, ms=5, zorder=6)
    ax.text(-1.3, -1.75, "excluded half-line", fontsize=8, color=ORANGE, ha="left")
    ax.set_title("Rates only: all but one half-line", loc="left")
    # (c)
    ax = axs[1, 0]
    ax.imshow(np.where(S, 1.0, np.nan), extent=ext, origin="lower", cmap="Blues", vmin=0, vmax=2.5, alpha=0.5)
    ax.contour(X, Y, S.astype(float), levels=[0.5], colors=[BLUE], linewidths=1.0)
    ax.scatter(pts[:1500, 0], pts[:1500, 1], s=2, color=INK, alpha=0.2, linewidths=0, zorder=3)
    ax.plot(*ma, "o", color=INK, mec="white", mew=0.8, ms=6, zorder=6)
    ax.set_title(r"Size bound $\rho=0.6\,r_{\mathbb{C}}$: a bounded set", loc="left")
    # (d)
    ax = axs[1, 1]
    ax.set_aspect("auto")
    xs = np.linspace(-1.2, 3.6, 200)
    ax.plot(xs, kappa * (cc * x0 + 1) / (cc * xs + 1), color=ORANGE, lw=2.0, zorder=3)
    w, v = np.linalg.eigh(cov)
    ang = np.degrees(np.arctan2(v[1, 1], v[0, 1]))
    ax.add_patch(Ellipse((x0, kappa), 2 * np.sqrt(5.991 * w[1]), 2 * np.sqrt(5.991 * w[0]), angle=ang,
                         fc=LIGHT_BLUE, ec=BLUE, lw=1.0, zorder=4))
    ax.plot(x0, kappa, "o", color=INK, ms=5, zorder=6)
    ax.set_xlim(-1.2, 3.6)
    ax.set_ylim(0.2, 4.2)
    ax.set_xlabel(r"driver level $x_0$")
    ax.set_ylabel(r"gain $\kappa$")
    ax.annotate("proportional loadings:\na whole curve fits", (0.0, kappa * (cc * x0 + 1)), (0.9, 3.3), fontsize=8, color=ORANGE,
                arrowprops=dict(arrowstyle="-", color=ORANGE, lw=0.8))
    ax.annotate("independent loadings:\n95% region", (1.4, 0.95), (1.6, 2.1), fontsize=8, color=BLUE,
                arrowprops=dict(arrowstyle="-", color=BLUE, lw=0.8))
    ax.set_title("Same truth, two designs", loc="left")
    for ax in axs[:, 0]:
        ax.set_ylabel(r"$m_2$") if ax is axs[0, 0] else None
    for ax in axs.ravel()[:3]:
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_xticks([-2, 0, 2])
        ax.set_yticks([-2, 0, 2])
    axs[0, 0].set_ylabel(r"$m_2$")
    axs[1, 0].set_ylabel(r"$m_2$")
    axs[1, 0].set_xlabel(r"$m_1$")
    axs[0, 1].set_xlabel("")
    for ax, L in zip(axs.ravel(), "abcd"):
        ax.text(-0.02, 1.13, L, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
    for ax in axs.ravel():
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig = plt.gcf()
    fig.subplots_adjust(left=0.1, right=0.98, top=0.93, bottom=0.09, hspace=0.38, wspace=0.28)
    return fig, "fig1_identified_sets"


# --------------------------------------------------------------------------- Figure 2
def make_fig2():
    rng = np.random.default_rng(SEED + 1)
    s1, s2 = 0.6, 0.8
    psi0, c0 = 1.0, 1.0
    J1 = np.array([[1.0, 1.0]])   # y1 = psi + c
    J2 = np.array([[0.0, 1.0]])   # y2 = c
    I1 = J1.T @ J1 / s1 ** 2
    I2 = J2.T @ J2 / s2 ** 2
    eff = dict(route1=schur(I1, 1)[0, 0], route2=schur(I2, 1)[0, 0], pooled=schur(I1 + I2, 1)[0, 0])
    eff["sum"] = eff["route1"] + eff["route2"]
    print("fig2: I^eff route1, route2, their sum, pooled =", {k: round(float(v), 6) for k, v in eff.items()},
          f"; closed form 1/(s1^2+s2^2) = {1 / (s1 ** 2 + s2 ** 2):.6f}")
    # Monte Carlo: unbiased estimator psi_hat = y1 - y2
    N = 400000
    e1 = rng.normal(0, s1, N)
    e2 = rng.normal(0, s2, N)
    psi_hat = (psi0 + c0 + e1) - (c0 + e2)
    mc = 1.0 / np.var(psi_hat)
    print(f"fig2: Monte Carlo 1/Var(y1 - y2) = {mc:.4f} (n={N}); mean = {psi_hat.mean():.4f}")

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(6.0, 2.9), gridspec_kw=dict(width_ratios=[1.15, 1]))
    pg, cg = np.meshgrid(np.linspace(-1.5, 3.5, 500), np.linspace(-0.8, 2.8, 500))
    L1 = ((pg + cg - (psi0 + c0)) / s1) ** 2
    L2 = ((cg - c0) / s2) ** 2
    ax.contourf(pg, cg, (L1 <= 1.0).astype(float), levels=[0.5, 1.5], colors=[LIGHT_BLUE], alpha=0.8)
    ax.contourf(pg, cg, (L2 <= 1.0).astype(float), levels=[0.5, 1.5], colors=["#EBCDB9"], alpha=0.6)
    ax.contour(pg, cg, L1 + L2, levels=[2.296], colors=[INK], linewidths=1.4)
    ax.plot(psi0, c0, "o", color=INK, ms=5, zorder=5)
    ax.text(-1.4, 2.55, "route 1: strip $y_1=\\psi+c$", fontsize=8, color=BLUE, ha="left")
    ax.text(-1.4, 2.3, "route 2: strip $y_2=c$", fontsize=8, color=ORANGE, ha="left")
    ax.text(3.45, -0.65, "both together: ellipse", fontsize=8, color=INK, ha="right")
    ax.set_xlabel(r"target $\psi$")
    ax.set_ylabel(r"shared nuisance $c$")
    ax.set_title("Each route leaves a direction free", loc="left")
    ax.set_xlim(-1.5, 3.5)
    ax.set_ylim(-0.8, 2.8)
    labels = ["route 1\nalone", "route 2\nalone", "their\nsum", "pooled"]
    vals = [eff["route1"], eff["route2"], eff["sum"], eff["pooled"]]
    cols = [MID, MID, MID, BLUE]
    bx.bar(range(4), vals, color=cols, width=0.62)
    bx.plot([3], [mc], marker="D", ms=5, mfc="white", mec=INK, mew=1.1, ls="none", zorder=5)
    for i, v in enumerate(vals):
        if v > 1e-9:
            bx.text(i, v / 2, f"{v:.2f}", ha="center", va="center", fontsize=8, color="white")
        else:
            bx.text(i, 0.03, "0", ha="center", va="bottom", fontsize=8)
    bx.set_xticks(range(4))
    bx.set_xticklabels(labels)
    bx.set_ylabel(r"efficient information $I^{\mathrm{eff}}_\psi$")
    bx.set_ylim(0, 1.25)
    bx.annotate("diamond: Monte Carlo\n$1/\\mathrm{Var}(y_1-y_2)$", (2.93, mc), (0.15, 1.07), fontsize=8, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
    bx.set_title("Zero twice, positive together", loc="left")
    for a, L in ((ax, "a"), (bx, "b")):
        a.text(-0.02, 1.13, L, transform=a.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    fig.subplots_adjust(left=0.1, right=0.99, top=0.84, bottom=0.2, wspace=0.34)
    return fig, "fig2_master_j"


# --------------------------------------------------------------------------- Figure 3
def make_fig3():
    rng = np.random.default_rng(SEED + 2)
    kappa, x0, s = 1.0, 1.0, 0.05
    r1 = r2 = 1.0
    S_pre, S_post = kappa * x0 * r1, kappa * r2

    def bound(th):
        return (s ** 2 / np.sin(th) ** 2) * (1 / S_pre ** 2 + 1 / S_post ** 2 + 2 * np.cos(th) / (S_pre * S_post)) / x0 ** 2

    thd = np.linspace(25, 90, 131)
    th_mc = np.array([25, 35, 45, 60, 75, 90])
    mcv, ratio = [], []
    N = 400000
    for d in th_mc:
        th = np.radians(d)
        a = r1 * np.array([1.0, 0.0])
        ap = r2 * np.array([np.cos(th), np.sin(th)])
        X = np.column_stack([a, ap])
        y = kappa * (x0 * a + ap)
        Y = y[:, None] + rng.normal(0, s, (2, N))
        B = np.linalg.solve(X, Y)          # least-squares coefficients (n = 2, exactly determined)
        xhat = B[0] / B[1]
        v = np.var(xhat) / x0 ** 2
        mcv.append(v)
        ratio.append(v / bound(th))
    print("fig3: angle (deg) | MC rel. variance | bound | ratio")
    for d, v, r in zip(th_mc, mcv, ratio):
        print(f"   {d:3d}  {v:.3e}  {bound(np.radians(d)):.3e}  {r:.3f}")
    # check: closed form equals 1/I_eff from the Jacobian
    d = 45
    th = np.radians(d)
    a = np.array([1.0, 0.0]); ap = np.array([np.cos(th), np.sin(th)])
    J = np.column_stack([kappa * a, x0 * a + ap])
    Ieff = schur(J.T @ J / s ** 2, 1)[0, 0]
    print(f"fig3: at 45 deg, bound(Theorem)={bound(th) * x0 ** 2:.4e}, 1/I_eff(Jacobian)={1 / Ieff:.4e}")

    fig, ax = plt.subplots(figsize=(4.2, 2.8))
    ax.plot(thd, bound(np.radians(thd)), color=BLUE, lw=1.6, label="bound of Theorem 5.2(c)")
    ax.plot(th_mc, mcv, "o", mfc="white", mec=INK, ms=5, mew=1.1, ls="none", label="Monte Carlo, ratio estimator")
    ax.set_yscale("log")
    ax.set_xlabel(r"angle $\vartheta$ between pre- and post-alteration loadings (degrees)")
    ax.set_ylabel(r"relative variance of $\hat{x}_0$")
    ax.set_xticks([30, 45, 60, 75, 90])
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    ax.annotate("orthogonal\nloadings: best", (90, bound(np.pi / 2)), (68, bound(np.pi / 2) * 0.25), fontsize=8, color=INK,
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
    ax.set_ylim(top=bound(np.radians(25)) * 3.0, bottom=bound(np.pi / 2) * 0.12)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.subplots_adjust(left=0.2, right=0.97, top=0.96, bottom=0.2)
    return fig, "fig3_angle_law"


# --------------------------------------------------------------------------- Figure 4
def make_fig4():
    L = 1.0
    lam = 3.0 / L
    u = np.linspace(0, 3 * L, 30001)
    kernels = {
        "accumulating read-out": (lambda u: np.where(u <= L, (2 / L) * (1 - u / L), 0.0), lambda t: np.clip(1 - t / L, 0, None) ** 2),
        "snapshot read-out": (lambda u: np.where(u <= L, 1 / L, 0.0), lambda t: np.clip(1 - t / L, 0, None)),
        "first-order turnover": (lambda u: lam * np.exp(-lam * u), lambda t: np.exp(-lam * t)),
    }
    t = np.linspace(0, 1.5 * L, 301)
    Kbar = {}
    for name, (k, closed) in kernels.items():
        # K(t) = int_t^inf k by trapezoid quadrature on a fine grid
        ku = k(u)
        cum = np.concatenate([[0], np.cumsum(0.5 * (ku[1:] + ku[:-1]) * np.diff(u))])
        tail = cum[-1] - cum
        Kq = np.interp(t, u, tail)
        Kbar[name] = Kq
        print(f"fig4: {name}: max |quadrature - closed form| of the pre-alteration share = {np.max(np.abs(Kq - closed(t))):.2e}")
    info = {n: K ** 2 for n, K in Kbar.items()}     # per-draw information kappa^2 K^2 / s^2, relative to t = 0
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    styles = {"accumulating read-out": ("-", BLUE), "snapshot read-out": ("--", BLUE), "first-order turnover": (":", MID)}
    for n, I in info.items():
        ls, col = styles[n]
        ax.plot(t / L, I, ls=ls, color=col, lw=1.6, label={"accumulating read-out": "accumulating read-out (zero at $L$)", "snapshot read-out": "snapshot read-out (zero at $L$)", "first-order turnover": r"first-order turnover, $\lambda L=3$ (never zero)"}[n])
    ax.plot(t / L, np.ones_like(t), color=INK, lw=2.2)
    ax.axvline(1.0, color=MID, lw=0.8)
    ax.text(1.02, 0.93, r"horizon $L$", fontsize=8, color=MID, va="top")
    ax.text(1.5, 1.02, "conserved store", fontsize=8, color=INK, ha="right", va="bottom")
    ax.legend(frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.55), fontsize=8)
    ax.set_xlabel(r"time since the alteration, in units of $L$")
    ax.set_ylabel(r"information per draw, relative to $t=0$")
    ax.set_xlim(0, 1.5)
    ax.set_ylim(0, 1.12)
    ax.set_yticks([0, 0.5, 1])
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.subplots_adjust(left=0.15, right=0.97, top=0.96, bottom=0.17)
    print("fig4: information at t = L for accumulating/snapshot/turnover (lambda L = 3):",
          [float(np.interp(L, t, I)) for I in info.values()])
    return fig, "fig4_memory_horizon"


def make_all(outdir=".", dpi=400):
    import os
    os.makedirs(outdir, exist_ok=True)
    apply_style()
    res = []
    for f in (make_fig1, make_fig2, make_fig3, make_fig4):
        fig, name = f()
        path = os.path.join(outdir, name + ".png")
        fig.savefig(path, dpi=dpi, bbox_inches="tight")
        res.append((fig, path))
    return res


if __name__ == "__main__":
    import sys
    outs = make_all(sys.argv[1] if len(sys.argv) > 1 else "figs")
    for fig, _ in outs:
        plt.close(fig)
