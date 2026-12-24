"""Checks for RSR_research_level_24dec.md (T1, T2(b), T3, P). Seeds 20261227-29.
Needs numpy, scipy, networkx. Runtime ~2 min."""
import numpy as np, itertools, networkx as nx, warnings
warnings.filterwarnings('ignore')
trap=getattr(np,'trapezoid',None) or np.trapz
rng=np.random.default_rng(20261227)
def path_formula(B,i,k):
    p=len(B); G=nx.DiGraph(); G.add_nodes_from(range(p))
    G.add_edges_from((c,r) for r in range(p) for c in range(p) if r!=c and B[r,c]!=0)
    paths=[[k]] if i==k else list(nx.all_simple_paths(G,k,i)); tot=0
    for P in paths:
        prod=np.prod([B[P[j+1],P[j]] for j in range(len(P)-1)]) if len(P)>1 else 1.0
        C=[v for v in range(p) if v not in P]
        tot+=(-1)**(len(P)-1)*prod*(np.linalg.det(B[np.ix_(C,C)]) if C else 1.0)
    return tot
err=0
for _ in range(300):
    p=rng.integers(3,7); mask=rng.random((p,p))<0.45; np.fill_diagonal(mask,True)
    B=rng.normal(size=(p,p))*mask
    if abs(np.linalg.det(B))<1e-3: continue
    Ad=np.linalg.det(B)*np.linalg.inv(B)
    err=max(err,max(abs(Ad[i,k]-path_formula(B,i,k))/(1+abs(Ad[i,k])) for i in range(p) for k in range(p)))
print('T1 path-cofactor expansion, max rel err:',err)
def tree_data(T,k):
    par={c:pa for pa,c in nx.bfs_edges(T,k)}; order=[k]+[c for _,c in nx.bfs_edges(T,k)]
    ch={v:[d for d in T.neighbors(v) if par.get(d)==v] for v in T.nodes}
    return par,order,ch
def rho_of(A,T,k):
    par,order,ch=tree_data(T,k); B=-A; r={}
    for v in reversed(order): r[v]=B[v,v]-sum(B[v,d]*B[d,v]/r[d] for d in ch[v])
    return np.array([np.sign(r[v]) for v in range(len(A))])
def sigma(Q,rho,T,k):
    par,order,_=tree_data(T,k); s={}
    for v in order: s[v]=rho[k] if v==k else s[par[v]]*Q[v,par[v]]*rho[v]
    return np.array([s[v] for v in range(len(Q))])
rng=np.random.default_rng(20261229); viol=0; neg=0; n=0
for trial in range(300):
    p=int(rng.integers(3,8)); T=nx.random_labeled_tree(p,seed=int(rng.integers(1e9)))
    Q=np.zeros((p,p),int)
    for u,v in T.edges(): s=rng.choice([-1,1]); Q[u,v]=s; Q[v,u]=s
    np.fill_diagonal(Q,-1)
    for _ in range(3000):
        A=Q*np.exp(rng.normal(scale=1.5,size=(p,p)))
        if np.max(np.linalg.eigvals(A).real)>=0: continue
        n+=1; rho=rho_of(A,T,0); neg+=int(np.any(rho!=1))
        g=np.zeros(p); g[0]=1; viol+=int(np.any(np.sign(-np.linalg.solve(A,g))!=sigma(Q,rho,T,0)))
print('T1+T3 reciprocal trees: Hurwitz samples',n,' rho not all +:',neg,' sign-law mismatches:',viol)
Q=np.array([[1,0,1],[0,1,-1],[1,1,-1]]); worst=-1e9; cnt=0
for _ in range(200000):
    A=Q*np.exp(rng.normal(scale=2,size=(3,3)))
    if -np.trace(A)<=0: continue
    r1=-A[1,1]; r2=-A[2,2]-A[2,1]*A[1,2]/r1
    if r2<=0: continue
    cnt+=1; worst=max(worst,sum(np.linalg.det(A[np.ix_(c,c)]) for c in [[0,1],[0,2],[1,2]]))
print('T2(b): samples with trace<0, r2>0:',cnt,' max E2:',worst)
th=np.linspace(-np.pi,np.pi,20001); nn=np.arange(-30,31)
def J(v):
    x=th[:,None]+2*np.pi*nn; f=np.exp(-x**2/(2*v)).sum(1); fp=(-x/v*np.exp(-x**2/(2*v))).sum(1)
    return trap(fp**2/f,th)/trap(f,th)
print('P: J(v), 1/v, 2e^-v:',[(v,round(J(v),5),round(1/v,5),round(2*np.exp(-v),5)) for v in [0.1,0.5,1,2,4,6]])
rng=np.random.default_rng(20261227)
w=2*np.pi; sig=0.2; D=sig**2/2; dt=0.002; R=4000; z=np.ones(R,complex); out={}
for step in range(1,int(20/dt)+1):
    z=z+((1+1j*w)-abs(z)**2)*z*dt+sig*np.sqrt(dt)*(rng.normal(size=R)+1j*rng.normal(size=R))
    t=step*dt
    for tt in (2,5,10,20):
        if abs(t-tt)<dt/2: out[tt]=(round(abs(np.mean(np.exp(1j*(np.angle(z)-w*t)))),4),round(np.exp(-D*tt),4))
print('P: Stuart-Landau |E e^{i(theta-wt)}| vs e^{-Dt}:',out)
