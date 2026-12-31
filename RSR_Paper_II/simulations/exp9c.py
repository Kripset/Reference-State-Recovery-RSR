import json,sys
sys.argv=['x']
exec(open('exp9.py').read().split("grid={}")[0])
from scipy.optimize import minimize
rng2=np.random.default_rng(5)
Dtr=[r['Ap']-r['A0'] for r in train]
M=np.hstack(Dtr); U,s,_=np.linalg.svd(M)
rho=np.quantile([np.linalg.norm(D,2) for D in Dtr],.95)
V=rng2.normal(size=(30000,3)); V/=np.linalg.norm(V,axis=1)[:,None]
out={}
sub=test[:400]
for k in (0,1,2):
    if k:
        L=U[:,-k:]; t=np.quantile([np.linalg.norm(L.T@D,2) for D in Dtr],.95)
    bounded=[]
    for r in sub:
        AV=V@r['Ap'].T
        c1=np.linalg.norm(AV,axis=1)/rho
        c=c1 if k==0 else np.maximum(c1,np.linalg.norm(AV@L,axis=1)/t)
        j=np.argmin(c); x0=V[j]
        f=lambda v:(lambda w:max(np.linalg.norm(r['Ap']@w)/rho,(np.linalg.norm(L.T@(r['Ap']@w))/t if k else 0)))(v/np.linalg.norm(v))
        o=minimize(f,x0,method='Nelder-Mead',options=dict(xatol=1e-8,fatol=1e-10,maxiter=2000))
        bounded.append(o.fun>1)
    out[f"k={k}"]=float(np.mean(bounded))
print(out); json.dump(out,open('out/results9c.json','w'))
