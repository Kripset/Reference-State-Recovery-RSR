import json, numpy as np
rng=np.random.default_rng(20261129)
def sig(M): return np.linalg.svd(M,compute_uv=False)
def stable(p):
    while True:
        A=-(np.eye(p)*rng.uniform(.8,1.6)+.5*rng.standard_normal((p,p)))
        if np.all(np.linalg.eigvals(A).real<-.3): return A
def member(Ap,gt,rho,m,beta=0.0):
    return np.linalg.norm(Ap@m+gt)<=rho*np.linalg.norm(m)+beta+1e-12
out={}
# 1. rho underestimation sweep (no offset)
cs=[0.5,0.7,0.8,0.9,1.0,1.2]; cov={c:0 for c in cs}; n=0
while n<3000:
    p=4; A=stable(p); g=np.abs(rng.standard_normal(p))+.7
    D=rng.standard_normal((p,p)); Ap=A+D*0.3*sig(A)[-1]/sig(D)[0]*rng.uniform(.3,1)
    if np.max(np.linalg.eigvals(Ap).real)>=-.05: continue
    rho=sig(Ap-A)[0]
    if rho/sig(Ap)[-1]>=0.6: continue
    m0=-np.linalg.solve(A,g); n+=1
    for c in cs: cov[c]+=member(Ap,g,c*rho,m0)
out["rho_underestimation"]={"n":n,"coverage_by_factor":{str(c):cov[c]/n for c in cs}}
# 2. offset violation of A3: data identify g+b
betas=[0,0.02,0.05,0.1,0.2]; c0={b:0 for b in betas}; c1={b:0 for b in betas}; n=0
while n<3000:
    p=4; A=stable(p); g=np.abs(rng.standard_normal(p))+.7
    D=rng.standard_normal((p,p)); Ap=A+D*0.3*sig(A)[-1]/sig(D)[0]*rng.uniform(.3,1)
    if np.max(np.linalg.eigvals(Ap).real)>=-.05: continue
    rho=sig(Ap-A)[0]
    if rho/sig(Ap)[-1]>=0.6: continue
    m0=-np.linalg.solve(A,g); n+=1
    d=rng.standard_normal(p); d/=np.linalg.norm(d)
    for f in betas:
        b=f*np.linalg.norm(g)*d; gt=g+b
        c0[f]+=member(Ap,gt,rho,m0); c1[f]+=member(Ap,gt,rho,m0,beta=np.linalg.norm(b))
out["offset_violation"]={"n":n,"offset_over_norm_g":betas,"coverage_ignoring_offset":[c0[f]/n for f in betas],"coverage_with_beta_term":[c1[f]/n for f in betas]}
# 3. Table 1 diameter ratio and s_c ratio
rat=[]
for _ in range(1500):
    p=3; A=stable(p); g=np.abs(rng.standard_normal(p))+.7
    D=rng.standard_normal((p,p)); xi=rng.uniform(.05,.5)
    Ap=A+D; Ap=A+D*xi*sig(A)[-1]/sig(D)[0]
    if np.max(np.linalg.eigvals(Ap).real)>=-.02: continue
    rho=sig(Ap-A)[0]; sg=sig(Ap)[-1]; x=rho/sg
    if x>=0.5: continue
    L=Ap.T@Ap-rho**2*np.eye(p); Li=np.linalg.inv(L); c=-Li@Ap.T@g; R2=c@L@c-g@g
    ev=np.linalg.eigvalsh(Li); diam=2*np.sqrt(R2*ev[-1]); mh=-np.linalg.solve(Ap,g)
    rat.append(diam/(2*x/(1-x)*np.linalg.norm(mh)))
rat=np.array(rat); out["table1_diameter_over_bound"]={"n":len(rat),"min":float(rat.min()),"median":float(np.median(rat)),"max":float(rat.max())}
sc=[];lb=[]
for _ in range(1500):
    p=4; A=stable(p); G=rng.standard_normal((p,p)); G*=0.05/sig(G)[0]
    s0=sig(A)[-1]; s=np.linspace(0,60,3001); xs=np.array([ (x*sig(G)[0])/sig(A+x*G)[-1] for x in s]) 
    k=np.argmax(xs>=1) if (xs>=1).any() else None
    if k is None or k==0: continue
    sc.append(s[k]/(s0/sig(G)[0])); lb.append(s[k]>= s0/(2*sig(G)[0]))
sc=np.array(sc); out["sc_true_over_fixed"]={"n":len(sc),"min":float(sc.min()),"median":float(np.median(sc)),"max":float(sc.max()),"all_above_provable_bound":bool(all(lb))}
# 4. worked case r_C/sigma
A=np.array([[-1.0,-0.6,0.0],[0.5,-0.8,0.1],[0.0,0.2,-0.5]])
R=json.load(open("out/results4.json"))
print(list(R.keys()))
json.dump(out,open("out/results6.json","w"),indent=1); print(json.dumps(out,indent=1))
