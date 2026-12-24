"""Round 3 checks (24 Dec 2026): chains (tridiagonal sign patterns) and exact phase information.
Seed 20261229. Needs numpy, sympy. Runs in about a minute.
Convention: B = -A, node 0 = input end, chain 0-1-...-(n-1). beta_v = B_vv, c_v = B_{v,v+1} B_{v+1,v}.
B positive stable  <=>  A Hurwitz.  rho_v = sign of r_v, r_{n-1}=beta_{n-1}, r_v = beta_v - c_v / r_{v+1}.
"""
import numpy as np, sympy as sp
rng = np.random.default_rng(20261229)

def tri(b, x, y):
    return np.diag(b) + np.diag(x, 1) + np.diag(y, -1)

def rho_of(B):
    n = B.shape[0]; m = [np.linalg.det(B[v:, v:]) for v in range(n)] + [1.0]
    return tuple(int(np.sign(m[v]) * np.sign(m[v + 1])) for v in range(n))

# 1. Symbolic: 3x3 tridiagonal Hurwitz quantity H = E1*E2 - E3 (B positive stable needs E1,E2,E3,H > 0)
b0, b1, b2, c0, c1 = sp.symbols('b0 b1 b2 c0 c1', real=True)
Bs = sp.Matrix([[b0, 1, 0], [c0, b1, 1], [0, c1, b2]])
E1 = Bs.trace(); E3 = Bs.det()
E2 = sum(Bs.extract([i, j], [i, j]).det() for i, j in [(0, 1), (0, 2), (1, 2)])
H = sp.expand(E1 * E2 - E3)
claim = sp.expand((b0 + b1) * (b0 + b2) * (b1 + b2) - c0 * (b0 + b1) - c1 * (b1 + b2))
print('1. H identity holds:', sp.simplify(H - claim) == 0)
a, p, m = sp.symbols('a p m', positive=True)
print('   key identity p*m - (p-a)(m+a) =', sp.factor(sp.expand(p * m - (p - a) * (m + a))), '(= a(a+m-p) <= 0 when trace > 0)')

# 2. Numerical confirmation that the four strict length-3 classes are never stable (random search)
cases = {  # (beta signs, cycle signs, excluded rho)
    'b(-,-,+) k(-,-)': ((-1, -1, 1), (-1, -1), (-1, -1, 1)),
    'b(0,-,+) k(-,-)': ((0, -1, 1), (-1, -1), (-1, -1, 1)),
    'b(-,+,-) k(+,-)': ((-1, 1, -1), (1, -1), (-1, 1, -1)),
    'b(0,+,-) k(+,-)': ((0, 1, -1), (1, -1), (-1, 1, -1)),
}
for name, (bs, ks, ex) in cases.items():
    hits = stable = 0
    for _ in range(200000):
        b = np.array(bs) * np.exp(rng.uniform(-3, 3, 3)); b[np.array(bs) == 0] = 0
        x = np.exp(rng.uniform(-3, 3, 2)); y = np.array(ks) * np.exp(rng.uniform(-3, 3, 2))
        B = tri(b, x, y)
        if np.min(np.linalg.eigvals(B).real) > 0:
            stable += 1
            if rho_of(B) == ex: hits += 1
    print(f'2. {name}: stable samples {stable}, with excluded signature {hits}')

# 3. Length-4 witness against the rule "a saddle trailing block needs a damped node above it"
B = tri([-0.168, -0.483, 0.0, 3.384], [4.49, 0.659, 4.858], [-1.916, -3.23, -3.206])
print('3. witness eigenvalue real parts:', np.round(np.linalg.eigvals(B).real, 4))
print('   trailing minors:', [round(np.linalg.det(B[v:, v:]), 4) for v in range(4)], 'rho =', rho_of(B))

# 4. Concatenation (weak coupling): two stable segments with signatures joined by a tiny coupling
B1 = tri([-0.5, 3.0], [2.0], [-2.0])           # segment 0-1, stable
B2 = tri([-0.168, -0.483, 0.0, 3.384], [4.49, 0.659, 4.858], [-1.916, -3.23, -3.206])
eps = 1e-3
B = np.zeros((6, 6)); B[:2, :2] = B1; B[2:, 2:] = B2; B[1, 2] = eps; B[2, 1] = -eps
print('4. seg1 rho', rho_of(B1), 'seg2 rho', rho_of(B2), '-> joined rho', rho_of(B),
      'min Re eig', round(np.min(np.linalg.eigvals(B).real), 4))

# 5. Exact amplitude-conditioned phase variance vs Stuart-Landau simulation
def sl_sim(eps, omega, cp, T, dt, M):
    z = np.ones(M, complex)
    for _ in range(int(2.0 / dt)):
        dW = (rng.standard_normal(M) + 1j * rng.standard_normal(M)) * np.sqrt(dt)
        z = z + ((1 + 1j * omega) * z - (1 + 1j * cp) * np.abs(z) ** 2 * z) * dt + eps * dW
    z = np.abs(z) + 0j; th = np.zeros(M); prev = np.angle(z)
    for _ in range(int(T / dt)):
        dW = (rng.standard_normal(M) + 1j * rng.standard_normal(M)) * np.sqrt(dt)
        z = z + ((1 + 1j * omega) * z - (1 + 1j * cp) * np.abs(z) ** 2 * z) * dt + eps * dW
        ang = np.angle(z); th += np.angle(np.exp(1j * (ang - prev))); prev = ang
    return np.abs(z) - 1, th

def v_formulas(eps, cp, T):
    lam = 2.0; c = -2 * cp; su = sth = eps; E = 1 - np.exp(-lam * T)
    vfull = sth ** 2 * T + c ** 2 * (su ** 2 / lam ** 2) * (T - E / lam)
    veff = vfull - c ** 2 * su ** 2 * E ** 2 / (2 * lam ** 3)
    return (sth ** 2 + c ** 2 * su ** 2 / lam ** 2) * T, vfull, veff

for eps, cp, T in [(0.1, 1.0, 2.0), (0.1, 2.0, 2.0), (0.15, 1.5, 4.0), (0.1, 3.0, 1.0)]:
    u, th = sl_sim(eps, 1.0, cp, T, 0.002, 20000)
    X = np.c_[np.ones_like(u), u]; beta, *_ = np.linalg.lstsq(X, th, rcond=None)
    twoD, vf, ve = v_formulas(eps, cp, T)
    print(f'5. eps={eps} shear={cp} t1={T}: 2Dt1={twoD:.4f}  Var(theta) formula {vf:.4f} sim {th.var():.4f}  '
          f'Var(theta|amplitude) formula {ve:.4f} sim {np.var(th - X @ beta):.4f}')
