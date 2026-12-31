import numpy as np, json
exec(open('exp8.py').read().split("us=np.round")[0])
rng=np.random.default_rng(3)
def AD(u):
    SI,be=par(u); ma=eq(SI,be); Ap=Si@jac(ma,SI,be)@S; return Ap,Si@ma
Ds=np.array([AD(u)[0]-A0 for u in rng.uniform(0.05,0.95,60)])
print('cohort Delta sing vals (mean):',np.mean([np.linalg.svd(D,compute_uv=False) for D in Ds],0))
# stacked left space: smallest left singular direction of [D1 D2 ...]
Mst=np.hstack(list(Ds)); U_,s_,_=np.linalg.svd(Mst); l=U_[:,-1]
print('stack sv',s_,'l',l)
t=max(np.linalg.norm(l@D)/np.linalg.norm(D,2) for D in Ds); print('t=',t)
# grid test
g1=np.linspace(0.3,2.0,400); X,Y=np.meshgrid(g1,g1); P=np.stack([X.ravel(),Y.ravel()])
res={}
for u in (0.05,0.1,0.15,0.3,0.6):
    Ap,mat=AD(u); rt=np.linalg.norm(Ap-A0,2); g=-Ap@mat
    R=Ap@P+g[:,None]; nm=np.linalg.norm(P,axis=0)
    a=np.linalg.norm(R,axis=0)<=rt*nm
    b=np.abs(l@R)<=t*rt*nm
    cont_a=np.linalg.norm(Ap@(m0t-mat))<=rt*np.linalg.norm(m0t)
    cont_b=abs(l@(Ap@(m0t-mat)))<=t*rt*np.linalg.norm(m0t)
    res[u]=dict(contain_a=bool(cont_a),contain_ab=bool(cont_a and cont_b),frac_box_a=float(a.mean()),frac_box_ab=float((a&b).mean()))
    print(u,res[u],'xi',rt/np.linalg.svd(Ap,compute_uv=False).min())
json.dump(dict(t=float(t),stack_sv=list(map(float,s_)),res={str(k):v for k,v in res.items()}),open('out/results8b.json','w'),indent=1)
