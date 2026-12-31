import json,sys
sys.argv=['x']
exec(open('exp9.py').read().split("grid={}")[0])   # reuse model, train/test draws
out={}
for sig in (0.0,0.005,0.02):
    rng=np.random.default_rng(91)
    est=lambda M: M+rng.normal(0,sig,M.shape)
    Dtr=[est(r['Ap'])-est(r['A0']) for r in train]
    M=np.hstack(Dtr); U,s,_=np.linalg.svd(M)
    row=dict(scree=[float(x) for x in s])
    for k in (1,2):
        L=U[:,-k:]
        tr=np.array([np.linalg.norm(L.T@D,2) for D in Dtr]); t=np.quantile(tr,0.95)
        cov=[];bnd=[]
        for r in test:
            res=r['Ap']@(r['m0']-r['ma']); cov.append(np.linalg.norm(L.T@res)<=t*np.linalg.norm(r['m0'])+1e-12)
        row[f"k={k}"]=dict(t_hat=float(t),coverage=float(np.mean(cov)),
            ratio_to_rho=float(t/np.quantile([np.linalg.norm(D,2) for D in Dtr],0.95)))
    out[f"sig={sig}"]=row
# fraction of held-out with xi<1 under cohort rho (q95), by severity tercile, no noise
rho95=np.quantile([np.linalg.norm(r['Ap']-r['A0'],2) for r in train],.95)
b=[[],[],[]]
for r in test:
    sg=np.linalg.svd(r['Ap'],compute_uv=False).min(); k=0 if r['u']<.33 else (1 if r['u']<.66 else 2); b[k].append(rho95/sg<1)
out['frac_bounded_by_tercile']=[float(np.mean(x)) for x in b]; out['rho95']=float(rho95)
sg_all=[np.linalg.svd(r['Ap'],compute_uv=False).min() for r in test]; out['sigma_min_median']=float(np.median(sg_all))
json.dump(out,open('out/results9b.json','w'),indent=1)
print(json.dumps(out,indent=1))
