"""Length-4 chains: which trailing-minor signatures occur under stability (search; evidence, not proof).
Seed 20261230. Chain B = -A tridiagonal, B[v,v+1]=1 (no loss, diagonal similarity), B[v+1,v]=c_v with sign kappa_v.
Classes: beta_0..beta_2 in {-,0,+}, beta_3 in {-,+} (convention: beta_3 != 0), kappa in {-,+}^3: 432 classes.
Signature: signs of trailing minors (Delta_1, Delta_2, Delta_3) with Delta_0 = det B > 0.
Every occurring pair is certified by an exact rational Routh-Hurwitz check of a witness.
Prints counts; writes length4_table.csv. Runtime a few minutes."""
import numpy as np, itertools, csv
from fractions import Fraction as Fr
from scipy.optimize import minimize
rng=np.random.default_rng(20261230)
n=4
def build(beta,c):
    B=np.zeros(beta.shape[:-1]+(n,n)); 
    for v in range(n): B[...,v,v]=beta[...,v]
    for v in range(n-1): B[...,v,v+1]=1.0; B[...,v+1,v]=c[...,v]
    return B
def trailing(beta,c):
    # Delta_v = det B[v..n-1] via r recursion from the far end: Delta_v = beta_v*Delta_{v+1} - c_v*Delta_{v+2}
    D=[None]*(n+2); D[n]=np.ones(beta.shape[:-1]); D[n+1]=np.zeros(beta.shape[:-1])
    D[n-1]=beta[...,n-1]
    for v in range(n-2,-1,-1): D[v]=beta[...,v]*D[v+1]-c[...,v]*D[v+2]
    return np.stack(D[:n],-1)
def outer(bs,ks):
    # signatures allowed node by node (rho_v = sign r_v), with prod rho = +1; return as minor-sign tuples (D1,D2,D3)
    allowed={n-1:{bs[n-1]}}
    res=[]
    for rho in itertools.product([1,-1],repeat=n):
        if np.prod(rho)!=1: continue
        ok=rho[n-1]==bs[n-1]
        for v in range(n-2,-1,-1):
            terms=set()
            if bs[v]!=0: terms.add(bs[v])
            terms.add(-ks[v]*rho[v+1])  # sign of -c_v/r_{v+1}
            ok=ok and rho[v] in terms
        if ok:
            D=[int(np.prod(rho[v:])) for v in range(n)]
            res.append(tuple(D[1:]))
    return set(res)
def exact_ok(beta,c,sig):
    b=[Fr(x).limit_denominator(10**12) for x in beta]; cc=[Fr(x).limit_denominator(10**12) for x in c]
    for v in range(n):
        if (b[v]>0)-(b[v]<0)!=bs_g[v]: return False
    for v in range(n-1):
        if (cc[v]>0)-(cc[v]<0)!=ks_g[v]: return False
    import sympy as sp
    B=sp.zeros(n,n)
    for v in range(n): B[v,v]=b[v]
    for v in range(n-1): B[v,v+1]=1; B[v+1,v]=cc[v]
    x=sp.symbols('x'); p=sp.Poly((x*sp.eye(n)+B).det(),x).all_coeffs()  # char poly of A=-B: det(xI - A)=det(xI+B)
    a=[sp.Rational(t) for t in p]  # a0=1,a1..a4
    a1,a2,a3,a4=a[1],a[2],a[3],a[4]
    H=[a1, a1*a2-a3, a3*(a1*a2-a3)-a1**2*a4, a4]
    if not all(h>0 for h in H): return False
    D=[None]*(n+2); D[n]=1; D[n+1]=0; D[n-1]=b[n-1]
    for v in range(n-2,-1,-1): D[v]=b[v]*D[v+1]-cc[v]*D[v+2]
    return D[0]>0 and tuple(1 if D[v]>0 else -1 for v in (1,2,3))==sig and all(D[v]!=0 for v in range(n))
classes=[(bs,ks) for bs in itertools.product([-1,0,1],[-1,0,1],[-1,0,1],[-1,1]) for ks in itertools.product([-1,1],repeat=3)]
rows=[]; n_outer=0; ps=0; cand_cut=0; cut_pairs=0; certified=0
for bs,ks in classes:
    bs_g,ks_g=np.array(bs),np.array(ks)
    O=outer(bs,ks)
    if not O: continue
    n_outer+=1
    N=40000
    mag=np.exp(rng.uniform(-3,3,size=(N,n))); beta=bs_g*mag
    c=ks_g*np.exp(rng.uniform(-4,4,size=(N,n-1)))
    B=build(beta,c); st=np.min(np.linalg.eigvals(B).real,-1)>0
    D=trailing(beta,c); sigs=np.sign(D[:,1:]).astype(int)
    found={}
    for i in np.where(st)[0]:
        s=tuple(sigs[i]); 
        if s in O and s not in found: found[s]=(beta[i],c[i])
    for s in O-set(found):
        def pen(z):
            z=np.clip(z,-8,8); be=bs_g*np.exp(z[:n]); cc=ks_g*np.exp(z[n:])
            lam=np.min(np.linalg.eigvals(build(be,cc)).real)
            Dv=trailing(be,cc)
            scale=1+np.abs(Dv)
            return max(0,1e-3-lam)+sum(max(0,1e-6-sg*Dv[v]/scale[v]) for v,sg in zip((1,2,3),s))+max(0,1e-6-Dv[0]/scale[0])
        for _ in range(25):
            z0=rng.uniform(-3,3,size=2*n-1)
            r=minimize(pen,z0,method='Nelder-Mead',options={'maxiter':3000,'xatol':1e-9,'fatol':1e-12})
            if r.fun==0:
                zx=np.clip(r.x,-8,8); found[s]=(bs_g*np.exp(zx[:n]),ks_g*np.exp(zx[n:])); break
    cert={s for s,(b_,c_) in found.items() if exact_ok(b_,c_,s)}
    certified+=len(cert)
    if cert: ps+=1
    miss=O-cert
    if cert and miss: cand_cut+=1; cut_pairs+=len(miss)
    rows.append((''.join('+-0'[[1,-1,0].index(x)] for x in bs),''.join('+-'[[1,-1].index(x)] for x in ks),len(O),len(cert),';'.join(''.join('+' if t>0 else '-' for t in s) for s in sorted(miss))))
with open('length4_table.csv','w',newline='') as f:
    w=csv.writer(f); w.writerow(['beta_signs','kappa_signs','outer_bound_size','certified_occurring','not_found']); w.writerows(rows)
print('length-4 classes:',len(classes),' with non-empty outer bound:',n_outer)
print('found potentially stable (certified witnesses, lower bound):',ps)
print('occurring (class,signature) pairs certified exactly:',certified)
print('candidate cuts: classes with an outer-bound signature never found:',cand_cut,' pairs:',cut_pairs)
