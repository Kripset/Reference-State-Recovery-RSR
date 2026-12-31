import json, numpy as np
sig=lambda M: np.linalg.svd(M,compute_uv=False)
def stable(rng,p,base=None):
    while True:
        A=-(np.eye(p)*rng.uniform(0.8,1.6)+0.5*rng.standard_normal((p,p)))
        if np.all(np.linalg.eigvals(A).real<-0.3): return A
def ell(Ap,g,rho):
    L=Ap.T@Ap-rho**2*np.eye(len(g)); Li=np.linalg.inv(L); c=-Li@Ap.T@g; R2=c@L@c-g@g
    return c,R2,L
def project(x,c,R2,L):
    d=x-c; q=d@L@d
    if q<=R2: return x
    return c+d*np.sqrt(R2/q)
rng=np.random.default_rng(14); p=2; nc=3
Bmat=rng.standard_normal((p,nc))*0.5
Apop=np.array([[-1.2,0.4],[-0.3,-1.0]])
def person(s):
    sA,sg=s
    c=rng.standard_normal(nc)
    while True:
        A=Apop+sA*rng.standard_normal((p,p))
        if np.all(np.linalg.eigvals(A).real<-0.3): break
    g=1.6+Bmat@c+sg*rng.standard_normal(p)
    return c,A,g
def sick(A,g):
    while True:
        D=rng.standard_normal((p,p)); D*=rng.uniform(0.10,0.45)*sig(A)[-1]/sig(D)[0]
        Ap=A+D
        if sig(Ap)[-1]<=0 or np.max(np.linalg.eigvals(Ap).real)>=-0.05: continue
        rho=sig(D)[0]
        if rho/sig(Ap)[-1]<0.5: return Ap,rho
out={}
for s in [(0.0,0.0),(0.05,0.1),(0.15,0.3),(0.3,0.6)]:
    # healthy training people: reference state observed
    Ctr=[];Mtr=[]
    for _ in range(2000):
        c,A,g=person(s); Ctr.append(c); Mtr.append(-np.linalg.solve(A,g))
    Ctr=np.array(Ctr); Mtr=np.array(Mtr); X=np.c_[np.ones(len(Ctr)),Ctr]
    beta=np.linalg.lstsq(X,Mtr,rcond=None)[0]; mean=Mtr.mean(0)
    rec=[]
    for _ in range(3000):
        c,A,g=person(s); m0=-np.linalg.solve(A,g); Ap,rho=sick(A,g)
        mp=-np.linalg.solve(Ap,g); cov=np.r_[1,c]@beta
        e=lambda x: np.linalg.norm(x-m0)/np.linalg.norm(m0)
        cen,R2,L=ell(Ap,g,rho); cen8,R28,L8=ell(Ap,g,0.8*rho) if 0.8*rho<sig(Ap)[-1] else (cen,R2,L)
        inside=lambda x,cc,rr,LL:(x-cc)@LL@(x-cc)<=rr+1e-12
        comb=project(cov,cen,R2,L)
        rec.append([e(mp),e(mean),e(cov),e(cen),e(comb),inside(m0,cen,R2,L),inside(m0,cen8,R28,L8)])
    R=np.array(rec,float)
    pred=Mtr-np.c_[np.ones(len(Ctr)),Ctr]@beta
    r2=1-np.sum(pred**2)/np.sum((Mtr-mean)**2)
    out[str(s[0])+"_"+str(s[1])]={"r2_covariates_in_reference":float(r2),
      "median_rel_err":{"plug_in":float(np.median(R[:,0])),"cohort_mean":float(np.median(R[:,1])),"covariate_matched":float(np.median(R[:,2])),"rsr_centre":float(np.median(R[:,3])),"rsr_plus_covariates":float(np.median(R[:,4]))},
      "coverage_true_rho":float(R[:,5].mean()),"coverage_rho_0.8":float(R[:,6].mean()),
      "frac_rsr_centre_beats_covariate":float(np.mean(R[:,3]<R[:,2])),"frac_combined_beats_covariate":float(np.mean(R[:,4]<R[:,2]))}
    print(s,json.dumps(out[str(s[0])+"_"+str(s[1])],indent=None))
json.dump(out,open("out/results14.json","w"),indent=1)
