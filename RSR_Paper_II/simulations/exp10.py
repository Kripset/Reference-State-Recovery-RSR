import json,sys
sys.argv=['x']
exec(open('exp9.py').read().split("grid={}")[0])
rngx=np.random.default_rng(10)
out={}
# ---- diagnostics: how loose is the norm class, and what drives xi
marg=[np.linalg.norm(r['Ap']@(r['m0']-r['ma']))/(np.linalg.norm(r['Ap']-r['A0'],2)*np.linalg.norm(r['m0'])) for r in test]
out['looseness_median_ratio_actual_to_bound']=float(np.median(marg))
sg=np.array([np.linalg.svd(r['Ap'],compute_uv=False).min() for r in test]); out['sigma_min_median']=float(np.median(sg))
# optimal diagonal rescaling of the variables to reduce xi (cohort-level)
from scipy.optimize import minimize
def xi_med(logd,rs):
    D=np.diag(np.exp(logd)); Di=np.linalg.inv(D)
    dn=[np.linalg.norm(Di@(r['Ap']-r['A0'])@D,2) for r in rs]; rho=np.quantile(dn,.95)
    s=[np.linalg.svd(Di@r['Ap']@D,compute_uv=False).min() for r in rs[:300]]
    return float(np.median(rho/np.array(s)))
o=minimize(lambda d:xi_med(np.r_[0,d],train),[0,0],method='Nelder-Mead',options=dict(maxiter=300))
out['xi_median_unscaled']=xi_med(np.zeros(3),test); out['xi_median_best_scaling']=xi_med(np.r_[0,o.x],test)
# ---- learned alteration class (convex hull of cohort alterations) with learned offset bound
Dtr=np.array([r['Ap']-r['A0'] for r in train])
cn=[np.linalg.norm(-r['A0']@r['m0']+r['Ap']@r['ma'])/np.linalg.norm(r['Ap']@r['ma']) for r in train]
betas={'beta_0':0.0,'beta_q95':float(np.quantile(cn,.95))}
def dist_hull(P,u,it=300):
    w=np.ones(len(P))/len(P)
    for k in range(it):
        x=w@P; g=P@(x-u); i=np.argmin(g); d=P[i]-x
        den=d@d
        if den<1e-18: break
        gam=np.clip(-(x-u)@d/den,0,1); w*=(1-gam); w[i]+=gam
    return np.linalg.norm(w@P-u)
sub=test[:500]
res={}
for name,beta in betas.items():
    cov=[];wid=[]
    for r in sub:
        gp=np.linalg.norm(r['Ap']@r['ma'])
        P=Dtr@r['m0']                      # candidate points Delta_i m (m = true m0)
        u=r['Ap']@(r['m0']-r['ma'])
        cov.append(dist_hull(P,u)<=beta*gp)
        # sampled width of the set {(A'-D)^{-1}(A' ma - c)}
        W=rngx.dirichlet(np.ones(len(Dtr))*0.3,size=400)
        Dm=np.tensordot(W,Dtr,axes=(1,0))
        c=rngx.normal(size=(400,3)); c=c/np.linalg.norm(c,axis=1)[:,None]*beta*gp*rngx.uniform(0,1,(400,1))**(1/3)
        M=[]
        for D,cc in zip(Dm,c):
            Aa=r['Ap']-D
            if np.linalg.svd(Aa,compute_uv=False).min()<1e-6: continue
            M.append(np.linalg.solve(Aa,r['Ap']@r['ma']-cc))
        M=np.array(M); wid.append(float(np.linalg.norm(M.max(0)-M.min(0))/np.linalg.norm(r['ma'])))
    res[name]=dict(beta=beta,coverage=float(np.mean(cov)),median_sampled_width=float(np.median(wid)),
                   frac_width_below_1=float(np.mean(np.array(wid)<1)))
out['learned_class']=res
# distance of true m0 from m_a for reference
out['median_rel_distance_m0_to_ma']=float(np.median([np.linalg.norm(r['m0']-r['ma'])/np.linalg.norm(r['ma']) for r in sub]))
json.dump(out,open('out/results10.json','w'),indent=1); print(json.dumps(out,indent=1))
