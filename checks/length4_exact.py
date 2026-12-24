"""Length-4 chains, exact classification (Remark 3.11). Standard library only, no floating point, about 1 second.
B is tridiagonal, d_v = B_vv, c_v = B_{v,v+1} B_{v+1,v} with sign kappa_v; d_3 != 0, so 432 sign classes.
A cell is (signs of d, signs of c, rho) with rho_v = sgn r_v, r_3 = d_3, r_v = d_v - c_v/r_{v+1}.
Each of the 432*16 cells is shown to be exactly one of:
  recursion : rho cannot come out of the recursion for r_v with these signs
  inertia   : the sum of eps_v over the nodes with rho_v = -1 is not 0, where eps_0 = 1, eps_{v+1} = eps_v kappa_v.
              Reason: after a diagonal similarity M = E B is symmetric, E = diag(eps). If B is positive stable then
              E((1-t)B + tI) is symmetric and nonsingular for t in [0,1], so M and E have the same inertia; and M is
              congruent to diag(eps_v r_v). So as many eps_v rho_v as eps_v are positive.
  witness   : an exact rational positive stable matrix is given in length4_witnesses.json
  empty     : a certificate is given in length4_certificates.json
Certificate: the cell is the image of (0,inf)^m under an explicit parametrisation. A finite list of sign splits of
auxiliary polynomials covers it; on each piece sum_j s_j x^(a_j) G_j(x) has only nonpositive coefficients, with s_j > 0,
where each G_j is a product of Hurwitz quantities (positive when B is positive stable) and split polynomials taken with
their sign, and at least one G_j is a product of Hurwitz quantities only. That is a contradiction.
A stable B with some r_v = 0 (v < 3) can be perturbed to one with none, inside its class, so the count of potentially
stable classes loses nothing. The script also compares the result with the seeded search in length4_table.csv."""
import json,os,itertools,csv
from fractions import Fraction as Q
from collections import Counter,defaultdict
D=os.path.dirname(os.path.abspath(__file__))
W=json.load(open(D+'/length4_witnesses.json')); C=json.load(open(D+'/length4_certificates.json'))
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
    st=Counter(); outer=defaultdict(set); occ=defaultdict(set); why={}
    for bs in itertools.product((-1,0,1),(-1,0,1),(-1,0,1),(-1,1)):
        for ks in itertools.product((-1,1),repeat=3):
            for rho in itertools.product((-1,1),repeat=4):
                cell=(bs,ks,rho); k=key(cell); cl=(bs,ks)
                if not local(*cell): st['recursion']+=1; assert k not in W and k not in C; continue
                if rho.count(-1)%2==0: outer[cl].add(rho)
                if not balance(ks,rho): st['inertia']+=1; why[cell]='inertia'; assert k not in W and k not in C; continue
                assert (k in W)!=(k in C),cell
                if k in W:
                    b,c=[[Q(x) for x in y] for y in W[k]]
                    assert tuple(map(sg,b))==bs and tuple(map(sg,c))==ks and stable(b,c) and rho_of(b,c)==rho,cell
                    st['witness']+=1; occ[cl].add(rho)
                else: assert check_cert(cell),cell; st['empty']+=1; why[cell]='certificate'
    assert len(W)==st['witness'] and len(C)==st['empty']
    cut={cl:outer[cl]-occ[cl] for cl in occ if outer[cl]-occ[cl]}
    print('length-4 classes: 432  with non-empty outer bound:',len(outer))
    print('cells:',sum(st.values()),dict(sorted(st.items())))
    print('potentially stable classes (exact):',len(occ))
    print('occurring (class,signature) pairs (exact):',sum(map(len,occ.values())))
    print('classes where every outer-bound signature occurs:',len(occ)-len(cut))
    print('classes with a cut:',len(cut),' cut signatures:',sum(map(len,cut.values())),
          dict(sorted(Counter(why[cl+(r,)] for cl in cut for r in cut[cl]).items())))
    s={'+':1,'-':-1,'0':0}; ch=lambda t:''.join('0+-'[x] for x in t)
    def minors(rho):
        p=1; o=[]
        for x in rho[::-1]: p*=x; o.append(p)
        return ch(o[::-1][1:])
    print('differences from the seeded search (length4_table.csv, minor signs D1 D2 D3):')
    for r in csv.DictReader(open(D+'/length4_table.csv')):
        cl=tuple(tuple(s[x] for x in r[f]) for f in('beta_signs','kappa_signs'))
        assert len(outer[cl])==int(r['outer_bound_size'])
        miss=set(filter(None,r['not_found'].split(';'))); now={minors(x) for x in outer[cl]-occ[cl]}
        assert now<=miss                      # nothing the search certified is contradicted
        for m in sorted(miss-now): print('  d',ch(cl[0]),' kappa',ch(cl[1]),' signature',m,'occurs; the search did not find it')
