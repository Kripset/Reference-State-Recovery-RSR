import numpy as np, json
rng=np.random.default_rng(2718)
def width(Ap,g,rho,w):
    mh=-np.linalg.solve(Ap,g); B=Ap.T@Ap; L=B-rho**2*np.eye(len(g))
    Li=np.linalg.inv(L); nu2=rho**2*mh@B@Li@mh
    return 2*np.sqrt(nu2*(w@Li@w))
tot=0; viol=0; worst=0; viol_p=[0,0]; cnt={2:0,4:0}
for p in (2,4):
  for _ in range(1500):
    while True:
        A=rng.normal(size=(p,p))-1.5*np.sqrt(p)*np.eye(p)*0.5
        if np.linalg.eigvals(A).real.max()<-0.1: break
    D=rng.normal(size=(p,p)); D/=np.linalg.norm(D,2)
    g=rng.normal(size=p); w=rng.normal(size=p); w/=np.linalg.norm(w)
    # s grid: stop when xi>=0.97
    prev=0; ok=True; first=True; wl=[]
    for s in np.linspace(0.0005,3,1500):
        Ap=A+s*D; sm=np.linalg.svd(Ap,compute_uv=False)[-1]
        if s>=sm*0.97: break
        wl.append(width(Ap,g,s,w))
    wl=np.array(wl)
    if len(wl)<20: continue
    tot+=1; cnt[p]+=1
    d=np.diff(wl)
    if (d< -1e-12*np.maximum(1,wl[:-1])).any():
        viol+=1; viol_p[0 if p==2 else 1]+=1
        worst=max(worst,float((-d).max()/wl[:-1][np.argmin(d)]))
print(tot,viol,viol_p,cnt,worst)
json.dump(dict(tested=tot,violations=viol,by_p={'2':viol_p[0],'4':viol_p[1]},counts=cnt),open('out/results_mono.json','w'))
