"""Checks added after the referee report of 24 December 2026.

1. Theorem 3.2(c): the deflation proof, run as an algorithm.
2. Theorem 3.2(d): companion form, zero entries of h, and the excluded half-line.
3. Proposition 4.3(e): contraction of exact rows against the null-space formula.
4. Proposition 10.1: the nonlinear construction, integrated directly.
5. Theorem 5.16(b): the wrapped normal information for large v.

Run:  python checks_referee.py > checks_referee_output.txt
Seed: 20261231.
"""
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm, null_space
from scipy.signal import place_poles

SEED = 20261231
rng = np.random.default_rng(SEED)


def hurwitz(p):
    M = rng.normal(size=(p, p))
    return M - (np.linalg.eigvals(M).real.max() + 0.3 + rng.uniform()) * np.eye(p)


def abscissa(M):
    return np.linalg.eigvals(M).real.max()


# ------------------------------------------------------------ 1. Theorem 3.2(c)
def deflate(Ap, U, gt, m, tries=200):
    """Hurwitz A = A' - U F with A m = -gt, by the steps of the proof."""
    p, q = U.shape
    s = np.linalg.lstsq(U, Ap @ m + gt, rcond=None)[0]
    best = None
    for _ in range(tries):                     # any generic w in the open cone works;
        w = rng.normal(size=p)                 # keep the best conditioned one
        M = np.vstack([m, gt])
        if np.linalg.matrix_rank(M, tol=1e-9) == 2:   # aim into the cone wm>0, wg>0
            goal = rng.uniform(0.2, 1, size=2) * [np.linalg.norm(m), np.linalg.norm(gt)]
            w = w + np.linalg.pinv(M) @ (goal - M @ w)
        if (w @ m) * (w @ gt) <= 0:
            continue
        w /= np.linalg.norm(w)
        c = w @ U
        V = np.column_stack([c / (c @ c), null_space(c[None, :])])   # wUV = (1,0,..,0)
        W = U @ V
        K = null_space(w[None, :])
        A1K = K.T @ (Ap - np.outer(W[:, 0], w @ Ap)) @ K
        U2K = K.T @ W[:, 1:]
        C = np.hstack([np.linalg.matrix_power(A1K, j) @ U2K for j in range(p - 1)])
        score = np.linalg.svd(C, compute_uv=False)[-1] * min(abs(w @ m), abs(w @ gt))
        if best is None or score > best[0]:
            best = (score, w, V, W, K, A1K, U2K)
    _, w, V, W, K, A1K, U2K = best
    mu = (w @ gt) / (w @ m)
    f1 = w @ Ap + mu * w
    poles = -(1.0 + np.arange(p - 1) * 0.5)
    if p - 1 == 1:
        G = np.linalg.pinv(U2K) @ (A1K - poles[0] * np.eye(1))
    else:
        G = place_poles(A1K, U2K, poles).gain_matrix
    s2 = np.linalg.solve(V, s)[1:]
    # F2 = G K^T on ker w, and F2 m = s2 fixes it off ker w
    F2 = G @ K.T
    F2 = F2 + np.outer(s2 - F2 @ m, w) / (w @ m)
    F = V @ np.vstack([f1, F2])
    return Ap - U @ F, mu, poles, best[0]


def report(label, cases):
    res = [deflate(*c) for c in cases]
    e1 = max(np.linalg.norm(A @ c[3] + c[2]) / np.linalg.norm(c[2]) for (A, *_), c in zip(res, cases))
    ab = max(abscissa(A) for A, *_ in res)
    pe = np.array([np.abs(np.sort(np.linalg.eigvals(A)) - np.sort_complex(np.append(po, -mu))).max()
                   for A, mu, po, _ in res])
    ok = sum(abscissa(A) < 0 for A, *_ in res)
    print(f"  {label}: Hurwitz {ok} of {len(cases)}; largest abscissa {ab:.4f}; "
          f"max relative |Am+g| {e1:.1e}; eigenvalue error median {np.median(pe):.1e}, max {pe.max():.1e}")


def flat_point(Ap, U, gt):
    return -np.linalg.solve(Ap, gt) + np.linalg.solve(Ap, U @ rng.normal(size=U.shape[1]))


print("1. Theorem 3.2(c)")
cases = []
for _ in range(500):
    p = int(rng.integers(2, 7)); q = int(rng.integers(2, p + 1))
    Ap, U, gt = hurwitz(p), rng.normal(size=(p, q)), rng.normal(size=p)
    cases.append((Ap, U, gt, flat_point(Ap, U, gt)))
report("generic points of the flat, p=2..6, q=2..p", cases)
near, on = [], []
for _ in range(200):
    p = int(rng.integers(3, 7)); q = int(rng.integers(2, p + 1))
    Ap, gt = hurwitz(p), rng.normal(size=p)
    cols = [gt, Ap @ gt] + [rng.normal(size=p) for _ in range(q - 2)]
    U = np.column_stack(cols)                       # the whole line of gt lies in the flat
    c = rng.uniform(0.3, 2)
    d = np.linalg.solve(Ap, U @ rng.normal(size=q))
    d -= (d @ gt) * gt / (gt @ gt)
    side = np.linalg.solve(Ap, U)
    # a point of the flat at angle about 0.05 from the excluded ray
    v = side @ np.linalg.lstsq(side, d, rcond=None)[0]
    m = -c * gt + 0.05 * c * np.linalg.norm(gt) * v / np.linalg.norm(v)
    near.append((Ap, U, gt, m))
    on.append((Ap, U, gt, c * gt))
flat_err = max(np.linalg.norm((np.eye(len(g)) - U @ np.linalg.pinv(U)) @ (A @ m + g)) for A, U, g, m in near)
print(f"  near-ray points lie in the flat to {flat_err:.1e}")
report("5 per cent off the excluded ray", near)
report("on the line of g, c>0", on)
bad = []
for _ in range(200):
    p = int(rng.integers(3, 7)); q = int(rng.integers(2, p))
    Ap, U = hurwitz(p), rng.normal(size=(p, q))
    z = null_space(U.T) @ rng.normal(size=p - q)
    w = z @ (Ap - rng.normal() * np.eye(p)); w /= np.linalg.norm(w)
    c = w @ U
    V = np.column_stack([c / (c @ c), null_space(c[None, :])]); W = U @ V
    K = null_space(w[None, :])
    A1K = K.T @ (Ap - np.outer(W[:, 0], w @ Ap)) @ K; U2K = K.T @ W[:, 1:]
    C = np.hstack([np.linalg.matrix_power(A1K, j) @ U2K for j in range(p - 1)])
    sv = np.linalg.svd(C, compute_uv=False); bad.append(sv[-1] / sv[0])
print(f"  w=z(A'-lambda) with zU=0 loses controllability on ker w: max relative singular value {max(bad):.1e}")

# ------------------------------------------------------------ 2. Theorem 3.2(d)
print("2. Theorem 3.2(d)")


def rand_hurwitz_poly(p):
    roots = []
    while len(roots) < p:
        if p - len(roots) >= 2 and rng.random() < 0.5:
            a, b = -10 ** rng.uniform(-2, 2), 10 ** rng.uniform(-2, 2)
            roots += [a + 1j * b, a - 1j * b]
        else:
            roots.append(-10 ** rng.uniform(-3, 3))
    return np.real(np.poly(roots))[::-1]             # a_0..a_p


comp_err, n_in, bad_out, worst, ident, CNT = 0, 0, 0, -np.inf, 0, [0, 0]
for _ in range(400):
    p = int(rng.integers(2, 6))
    Ap, u = hurwitz(p), rng.normal(size=p)
    ctrb = np.column_stack([np.linalg.matrix_power(Ap, j) @ u for j in range(p)])
    t = np.linalg.solve(ctrb.T, np.eye(p)[-1])
    T = np.vstack([t @ np.linalg.matrix_power(Ap, j) for j in range(p)])
    h = rng.choice([-1, 0, 1], size=p) * rng.uniform(0.2, 2, size=p)
    if not h.any():
        continue
    gt = np.linalg.solve(T, h)
    for tm in (0.0, rng.uniform(0.2, 2), -rng.uniform(0.2, 2)):
        w = np.append(tm, -h)                        # w hat, length p+1
        m = np.linalg.solve(T, w[:p])
        r = Ap @ m + gt
        ident = max(ident, np.linalg.norm(r - u * (u @ r) / (u @ u)) / (1 + np.linalg.norm(r)))
        rule = ((h > 0).any() and (h < 0).any()) or ((h >= 0).all() and tm > 0) or ((h <= 0).all() and tm < 0)
        if rule:
            jp, jm = int(np.argmax(w)), int(np.argmin(w))
            def P(j, e):
                return np.poly([-1 / e] * (p - j) + [-e] * j)      # monic
            e = 0.5
            while not (P(jp, e)[::-1] @ w > 0 > P(jm, e)[::-1] @ w):
                e /= 2
            ra = np.array([-1 / e] * (p - jp) + [-e] * jp); rb = np.array([-1 / e] * (p - jm) + [-e] * jm)
            path = lambda x: np.poly(ra + 2 * x * (-1 - ra) if x < .5 else -1 + (2 * x - 1) * (rb + 1))
            lo, hi = 0.0, 1.0
            for _ in range(200):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if path(mid)[::-1] @ w > 0 else (lo, mid)
            a = path(lo)[::-1][:p]
            C = np.vstack([np.eye(p)[1:], -a])
            f = (T @ Ap)[-1] + a @ T                  # e_p^T T(A'-uf) = -a^T T
            A = Ap - np.outer(u, f)
            S = T @ A @ np.linalg.inv(T)
            comp_err = max(comp_err, np.abs(S - C).max() / np.abs(C).max())
            worst = max(worst, np.roots(np.append(a, 1)[::-1]).real.max())
            n_in += abs(np.append(a, 1) @ w) < 1e-8 * np.abs(np.append(a, 1) * w).max() * 10
        else:
            vals = np.array([rand_hurwitz_poly(p) @ w for _ in range(200)])
            bad_out += not ((vals > 0).all() or (vals < 0).all())
        CNT[0 if rule else 1] += 1
print(f"  h with zero entries allowed. Allowed points {CNT[0]}: Hurwitz polynomial found on the path in {n_in}, "
      f"largest root real part {worst:.1e}; companion form error {comp_err:.1e}")
print(f"  Excluded points {CNT[1]}: the sum changed sign over 200 Hurwitz polynomials in {bad_out}")
print(f"  reconstructed m lies in the flat to {ident:.1e}")

# --------------------------------------------------------- 3. Proposition 4.3(e)
print("3. Proposition 4.3(e)")


def contract(d, exact):
    """Components of the exact-row graph: returns N built by carrying gains, no linear algebra."""
    adj = {i: [] for i in range(d)}; fixed_v = set()
    for i, j, a, b in exact:
        if j is None:
            fixed_v.add(i)
        else:
            adj[i].append((j, -a / b)); adj[j].append((i, -b / a))
    seen, cols = {}, []
    for r in range(d):
        if r in seen:
            continue
        val = {r: 1.0}; stack = [r]; ok = True
        while stack:
            i = stack.pop()
            for j, g in adj[i]:
                if j not in val:
                    val[j] = g * val[i]; stack.append(j)
                elif abs(val[j] - g * val[i]) > 1e-9 * (1 + abs(val[j])):
                    ok = False                       # unbalanced cycle of exact rows
        seen.update(val)
        if ok and not fixed_v & set(val):
            c = np.zeros(d)
            for i, x in val.items():
                c[i] = x
            cols.append(c)
    return np.array(cols).T.reshape(d, len(cols))


def rows(d, n, exact=False):
    out = []
    for _ in range(n):
        a, b = rng.choice([-2, -1, 1, 2], size=2)
        if rng.random() < 0.3:
            out.append((int(rng.integers(d)), None, float(a), 0.0))
        else:
            i, j = rng.choice(d, size=2, replace=False); out.append((int(i), int(j), float(a), float(b)))
    return out


def mat(d, rs):
    M = np.zeros((len(rs), d))
    for k, (i, j, a, b) in enumerate(rs):
        M[k, i] = a
        if j is not None:
            M[k, j] = b
    return M


same_space = agree_id = agree_df = tot = nid = 0; verr = lim = 0.0
for _ in range(3000):
    d = int(rng.integers(2, 6))
    X, C = mat(d, rows(d, int(rng.integers(1, 7)))), mat(d, ex := rows(d, int(rng.integers(1, 4))))
    N = contract(d, ex); tot += 1
    rC = np.linalg.matrix_rank(C)
    same_space += N.shape[1] == d - rC and (N.size == 0 or np.abs(C @ N).max() < 1e-9)
    I = X.T @ X
    idd = np.linalg.matrix_rank(np.vstack([X, C])) == d
    idn = N.shape[1] == 0 or np.linalg.matrix_rank(X @ N) == N.shape[1]
    agree_id += idd == idn
    if idd and N.shape[1]:
        nid += 1
        cov = N @ np.linalg.inv(N.T @ I @ N) @ N.T
        # second way: an orthonormal null-space basis of C by SVD
        Q = null_space(C); cov2 = Q @ np.linalg.inv(Q.T @ I @ Q) @ Q.T
        verr = max(verr, np.abs(cov - cov2).max() / np.abs(cov2).max())
        big = np.linalg.inv(I + 1e8 * C.T @ C)
        lim = max(lim, np.abs(big - cov2).max() / np.abs(cov2).max())
        H = X @ cov @ X.T
        agree_df += np.linalg.matrix_rank(np.eye(len(X)) - H, tol=1e-7) == len(X) - (d - rC)
print(f"  {tot} random diagrams: contraction spans ker C in {same_space}; identification agrees in {agree_id}")
print(f"  {nid} identified with free directions: covariance error {verr:.1e}; residual df n-(d-r) in {agree_df}; "
      f"penalty 1e8 differs from the constrained covariance by at most {lim:.1e}")

# --------------------------------------------------------- 4. Proposition 10.1
print("4. Proposition 10.1")


def bump(r):                                         # 1 for r<=1/2, 0 for r>=1, smooth
    if r <= .5: return 1.0, 0.0
    if r >= 1: return 0.0, 0.0
    a, b = np.exp(-1 / (1 - r)), np.exp(-1 / (r - .5))
    da, db = -a / (1 - r) ** 2, b / (r - .5) ** 2
    return a / (a + b), (da * b - a * db) / (a + b) ** 2


def make(gt, m):
    p = len(m); sc = np.linalg.norm(m) / np.linalg.norm(gt); R = np.linalg.norm(m) / 2
    e1 = gt / np.linalg.norm(gt); mh = m / np.linalg.norm(m)
    v = mh - (mh @ e1) * e1
    if np.linalg.norm(v) < 1e-9:
        v = np.eye(p)[np.argmin(np.abs(e1))]; v = v - (v @ e1) * e1
    e2 = v / np.linalg.norm(v); th = np.arctan2(mh @ e2, mh @ e1)
    X = np.log(sc) * np.eye(p) + th * (np.outer(e2, e1) - np.outer(e1, e2))
    def rhs(_, y):
        x, D = y[:p], y[p:].reshape(p, p); r = np.linalg.norm(x); b, db = bump(r / R)
        J = b * X + (np.outer(X @ x, x) * db / (r * R) if r > 0 else 0)
        return np.concatenate([b * X @ x, (J @ D).ravel()])
    def f(x):
        if np.linalg.norm(x) >= R:
            return m - x
        y = solve_ivp(rhs, (0, 1), np.concatenate([x, np.eye(p).ravel()]), rtol=1e-9, atol=1e-11).y[:, -1]
        return -np.linalg.solve(y[p:].reshape(p, p), y[:p] - m)
    return f


e0 = fin = 0.0; runs = 0
for p, kind in [(2, "opposite"), (3, "opposite"), (4, "opposite"), (2, "random"), (3, "random")]:
    gt = rng.normal(size=p); m = -1.3 * gt if kind == "opposite" else rng.normal(size=p)
    f = make(gt, m); e0 = max(e0, np.linalg.norm(f(np.zeros(p)) - gt))
    for _ in range(12):
        x0 = rng.normal(size=p) * np.linalg.norm(m) * rng.choice([0.2, 1.0])
        z = solve_ivp(lambda _, x: f(x), (0, 25), x0, rtol=1e-7, atol=1e-9).y[:, -1]
        fin = max(fin, np.linalg.norm(z - m)); runs += 1
print(f"  p=2,3,4, m=-1.3 g or random: |f(0)-g| at most {e0:.1e}; {runs} trajectories end within {fin:.1e} of m")

# --------------------------------------------------------- 5. Theorem 5.16(b)
print("5. Theorem 5.16(b)")
for v in (4, 6, 8, 10):
    q = np.exp(-v / 2); n = np.arange(1, 12)
    F = lambda x: (1 + 2 * np.sum(q ** (n ** 2) * np.cos(n * x))) / (2 * np.pi)
    dF = lambda x: -np.sum(2 * n * q ** (n ** 2) * np.sin(n * x)) / (2 * np.pi)
    J = quad(lambda x: dF(x) ** 2 / F(x), -np.pi, np.pi, epsabs=1e-14, epsrel=1e-12)[0]
    print(f"  v={v}: J={J:.6g}, 2e^-v={2*np.exp(-v):.6g}, (J/2e^-v - 1)e^v={(J/(2*np.exp(-v))-1)*np.exp(v):.4f}")
