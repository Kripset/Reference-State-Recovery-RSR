"""Length-3 chains, exact classification (Theorem 3.10), in Python: a second, independent route to the
result of length3_resolve.wl. Standard library only, no floating point, no randomness, under a second.
B is tridiagonal (B = -A), d_v = B_vv, c_v = B_{v,v+1} B_{v+1,v} with sign kappa_v; d_2 != 0, so 72 sign classes.
A cell is (signs of d, signs of c, rho) with rho_v = sgn r_v, r_2 = d_2, r_v = d_v - c_v/r_{v+1}; the trailing
minors are tau_v = prod_{u>=v} r_u. Each of the 72*8 cells is shown to be exactly one of:
  local    : rho cannot come out of the recursion for r_v with these signs
  inertia  : the sum of eps_v over the nodes with rho_v = -1 is not 0, eps_0 = 1, eps_{v+1} = eps_v kappa_v
             (B is similar to E M with E = diag(eps), M symmetric and congruent to diag(eps_v r_v); if B is
             positive stable, E((1-t)B + tI) is nonsingular for t in [0,1], so M and E have the same inertia)
  witness  : an exact rational positive stable matrix, in length3_cell_witnesses.json
  empty    : a nonnegative-combination certificate, in length3_certificates.json: the cell is the image of
             (0,inf)^m under an explicit parametrisation; on each piece of a finite sign split,
             sum_j s_j x^(a_j) G_j(x) has only nonpositive coefficients with s_j > 0, where each G_j is a product
             of Hurwitz quantities (E1, E2, E3, E1 E2 - E3, all positive when B is positive stable) and split
             polynomials with their sign, and at least one G_j is a product of Hurwitz quantities only.
The cells are then read as the (class, signature) pairs of length3_resolve.wl, signature = (sgn tau_0,
sgn tau_1, sgn tau_2) with tau_0 > 0, and the counts are compared with that script's committed output
{288, 30, 258, 25}: pairs, pairs that occur, pairs empty, potentially stable classes. The witnesses are also
compared with those of length3_witnesses.py. Certificates and cell witnesses were found on 24 Dec 2026
(rsr_split/chain_law_opus56, verify_all.py); this script only checks them. Writes length3_exact.json."""
import json,os,itertools
from fractions import Fraction as Q
from collections import Counter,defaultdict
D=os.path.dirname(os.path.abspath(__file__))
W=json.load(open(D+'/length3_cell_witnesses.json')); C=json.load(open(D+'/length3_certificates.json'))
sg=lambda x:(x>0)-(x<0)
key=lambda c:'|'.join(','.join(map(str,x)) for x in c)
# ---- numbers
def coeffs(b,c):
    n=len(b); E=[Q(1)]+[Q(0)]*n          # E_k = sum over matchings and fixed points, by direct expansion
    def rec(v,k,p):
        if v==n: E[k]+=p; return
        rec(v+1,k,p); rec(v+1,k+1,p*b[v])
        if v+1<n: rec(v+2,k+2,-p*c[v])
    E[0]=Q(0); rec(0,0,Q(1)); return E
def stable(b,c):
    E=coeffs(b,c)
    if any(e<=0 for e in E): return False
    if len(b)==3: return E[1]*E[2]-E[3]>0
    return E[1]*E[2]*E[3]-E[3]**2-E[1]**2*E[4]>0      # Lienard-Chipart, n=4
def rho_of(b,c):
    r=Q(b[-1]); out=[sg(r)]
    for v in range(len(b)-2,-1,-1): r=b[v]-c[v]/r; out.append(sg(r))
    return tuple(out[::-1])
# ---- polynomials: dict exponent->coefficient
def add(p,q,s=1):
    r=defaultdict(Q,p)
    for k,v in q.items(): r[k]+=s*v
    return {k:v for k,v in r.items() if v}
def mul(p,q):
    r=defaultdict(Q)
    for k,v in p.items():
        for l,w in q.items(): r[tuple(map(sum,zip(k,l)))]+=v*w
    return {k:v for k,v in r.items() if v}
def neg(p): return {k:-v for k,v in p.items()}
def param(bs,ks,rho):
    """variables: |r_last|, then for v=n-2..0 the pair of free magnitudes (t_v=-c_v/r_{v+1} has forced sign ts)"""
    n=len(bs); m=1+sum(1 if bs[v]==0 else 2 for v in range(n-1)); i=[0]
    def X(s): e=tuple(int(j==i[0]) for j in range(m)); i[0]+=1; return {e:Q(s)}
    b=[None]*n;c=[None]*(n-1); b[-1]=r=X(bs[-1])
    for v in range(n-2,-1,-1):
        ts=-ks[v]*rho[v+1]
        if bs[v]==0: t=X(ts); rn=t; b[v]={}
        elif bs[v]==ts: b[v]=X(bs[v]); t=X(ts); rn=add(b[v],t)
        elif rho[v]==bs[v]: rn=X(rho[v]); t=X(ts); b[v]=add(rn,t,-1)
        else: b[v]=X(bs[v]); rn=X(rho[v]); t=add(rn,b[v],-1)
        c[v]=neg(mul(t,r)); r=rn
    return m,b,c
def pcoeffs(m,b,c):
    n=len(b); one={(0,)*m:Q(1)}; E=[{} for _ in range(n+1)]
    def rec(v,k,p):
        if v==n: E[k]=add(E[k],p); return
        rec(v+1,k,p); rec(v+1,k+1,mul(p,b[v]))
        if v+1<n: rec(v+2,k+2,neg(mul(p,c[v])))
    rec(0,0,one); return E
def polys(cell):
    m,b,c=param(*cell); n=len(b); E=pcoeffs(m,b,c)
    H={f'E{k}':E[k] for k in range(1,n+1)}; H['H2']=add(mul(E[1],E[2]),E[3],-1); F={}
    if n==4:
        H['H3']=add(mul(H['H2'],E[3]),mul(mul(E[1],E[1]),E[4]),-1)
        H['K']=add(mul(E[2],E[3]),mul(E[1],E[4]),-1)     # E1*K = H3+E3^2, so K>0
        q=add(mul(b[0],b[1]),c[0],-1); w=add(mul(b[2],b[3]),c[2],-1); z=add(q,w,-1); s=add(b[0],b[1]); u=neg(add(b[2],b[3]))
        g=add(b[0],b[3]); h=add(b[1],b[2]); d=E[1]
        F={'z':z,'zc':add(z,c[1],-1),'al':add(mul(d,w),E[3],-1),'si':add(H['H2'],mul(d,w),-1),
           'g1':add(mul(s,z),mul(g,c[1])),'g2':add(mul(h,c[1]),mul(u,z),-1)}
    return m,H,F
def check_leaf(m,H,G,terms):
    if terms[0][0].startswith('EMPTY'): return False
    tot={};strict=False
    for nm,mo,s in terms:
        s=Q(s); assert s>0 and all(e>=0 for e in mo)
        p={tuple(mo):s}; fs=nm.split('.')
        for f in fs: p=mul(p,G[f])
        strict|=all(f in H for f in fs); tot=add(tot,p)
    return strict and all(v<=0 for v in tot.values())
def covers(splits):          # the sign splits must be the leaves of a binary tree
    if splits==[[]]: return True
    if not splits or any(not s for s in splits): return False
    k=splits[0][0][0]
    if any(s[0][0]!=k for s in splits): return False
    return all(covers([s[1:] for s in splits if s[0][1]==e]) for e in(1,-1))
def check_cert(cell):
    m,H,F=polys(cell); L=C[key(cell)]
    if not covers([s for s,_ in L]): return False
    for s,terms in L:
        G=dict(H); G.update({('+' if e>0 else '-')+k:(F[k] if e>0 else neg(F[k])) for k,e in s})
        if not check_leaf(m,H,G,terms): return False
    return True
def local(bs,ks,rho):
    if rho[-1]!=bs[-1]: return False
    return all(rho[v] in (bs[v],-ks[v]*rho[v+1]) for v in range(len(bs)-1))
def balance(ks,rho):
    e=[1]
    for k in ks: e.append(e[-1]*k)
    return sum(x for x,r in zip(e,rho) if r<0)==0

if __name__=="__main__":
    import re
    n=3; st=Counter(); occ=defaultdict(set)
    for bs in itertools.product((-1,0,1),repeat=n-1):
        for bl in(-1,1):
            for ks in itertools.product((-1,1),repeat=n-1):
                for rho in itertools.product((-1,1),repeat=n):
                    cell=(bs+(bl,),ks,rho); k=key(cell)
                    if not local(*cell): st['local']+=1; assert k not in W and k not in C; continue
                    if not balance(ks,rho): st['inertia']+=1; assert k not in W and k not in C; continue
                    assert (k in W)!=(k in C),cell
                    if k in W:
                        b,c=[[Q(x) for x in y] for y in W[k]]
                        assert tuple(map(sg,b))==cell[0] and tuple(map(sg,c))==ks and stable(b,c) and rho_of(b,c)==rho,cell
                        st['witness']+=1; occ[cell[:2]].add(rho)
                    else:
                        assert check_cert(cell),cell; st['empty']+=1
    assert len(W)==st['witness'] and len(C)==st['empty']
    # (class, signature) pairs as in length3_resolve.wl
    tau=lambda r:(r[0]*r[1]*r[2],r[1]*r[2],r[2])
    sigs=[(1,s1,s2) for s1 in(1,-1) for s2 in(1,-1)]
    classes=[(bs+(bl,),ks) for bs in itertools.product((-1,0,1),repeat=2) for bl in(-1,1) for ks in itertools.product((-1,1),repeat=2)]
    pairs=[(cl,s) for cl in classes for s in sigs]
    occurs={(cl,s) for cl in classes for s in sigs if any(tau(r)==s for r in occ[cl])}
    ps={cl for cl,_ in occurs}
    counts=[len(pairs),len(occurs),len(pairs)-len(occurs),len(ps)]
    wl=open(D+'/length3_resolve_output.txt').read()
    wl_counts=[int(x) for x in re.findall(r'-?\d+',wl.strip().splitlines()[-1])]
    # the 30 witnesses of length3_witnesses.py name the same 30 pairs
    lw=open(D+'/length3_witnesses.py').read()
    lw_pairs=set()
    for m in re.finditer(r"\(\(([-0-9,]+)\),\(([-0-9,]+)\),\(([-0-9,]+)\),",lw):
        b,c,s=[tuple(int(x) for x in g.split(',')) for g in m.groups()]
        lw_pairs.add(((b,c),s))
    out={'cells':sum(st.values()),'by_kind':dict(sorted(st.items())),
         'pairs_occur_empty_classes':counts,'length3_resolve_wl_output':wl_counts,
         'agrees_with_wl':counts==wl_counts,
         'same_pairs_as_length3_witnesses_py':lw_pairs==occurs,
         'potentially_stable_classes':sorted([list(map(list,c)) for c in ps])}
    json.dump(out,open(D+'/length3_exact.json','w'),indent=1)
    print('cells',out['cells'],out['by_kind'])
    print('pairs, occur, empty, potentially stable classes:',counts,'; length3_resolve.wl:',wl_counts)
    print('agrees with length3_resolve.wl:',out['agrees_with_wl'],'; same 30 pairs as length3_witnesses.py:',out['same_pairs_as_length3_witnesses_py'])
    assert out['agrees_with_wl'] and out['same_pairs_as_length3_witnesses_py']
