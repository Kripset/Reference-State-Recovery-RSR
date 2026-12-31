import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import experiments as E
from experiments import width, smin, hurwitz
OUT=E.OUT
rng=np.random.default_rng(20261127)
R={}
BL,OR,GR="#2b5d8f","#c9722a","#4c9a2a"
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})

# ---- worked case ----
A=np.array([[-1.0,-0.6,0.0],[0.5,-0.8,0.1],[0.0,0.2,-0.5]]); g=np.array([1.0,0.4,0.3])
D0=np.array([[0.10,-0.15,0.05],[-0.12,0.08,0.0],[0,0,0]])
assert hurwitz(A,0.05)
lo,hi=0.0,5.0
for _ in range(80):
    s=0.5*(lo+hi); rb=1.2*s*np.linalg.norm(D0,2)
    if rb<0.3*smin(A+s*D0): lo=s
    else: hi=s
s=lo; D=s*D0; Ap=A+D; rho_true=np.linalg.norm(D,2); rho_b=1.2*rho_true
assert hurwitz(Ap,0.02)
m0=-np.linalg.solve(A,g); mh=-np.linalg.solve(Ap,g); b=np.zeros(3); ma=-np.linalg.solve(Ap,g+b)  # no offset (assumption A3), so ma equals the plug-in point
S=dict(Ap=Ap,g=g,rho=float(rho_b),p=3,mhat=mh)
ax=np.eye(3)
def wd(rows): 
    out=[]
    for j in range(3):
        r=width(S,ax[j],rows=rows); out.append(None if r is None else r[0])
    return out
W0=wd(()); W1=wd((2,)); 
# wrong: rows 1,2 assumed preserved
rw=width(S,ax[0],rows=(1,2)); 
res_wrong=float(abs(Ap[1]@m0+g[1]))
R["worked"]=dict(A=A.tolist(),g=g.tolist(),Delta=D.tolist(),Aprime=Ap.tolist(),rho_true=float(rho_true),rho_bound=float(rho_b),
  sigma_min=float(smin(Ap)),xi=float(rho_b/smin(Ap)),m0=m0.tolist(),mhat=mh.tolist(),ma=ma.tolist(),
  norm_mhat=float(np.linalg.norm(mh)),dist_m0_mhat=float(np.linalg.norm(m0-mh)),
  widths_k0=W0,widths_k1=W1,
  contains_k0=bool(np.linalg.norm(Ap@m0+g)<=rho_b*np.linalg.norm(m0)),
  residual_row3_at_m0=float(abs(Ap[2]@m0+g[2])),
  wrong_rows12_residual_row2=res_wrong,
  wrong_set_nonempty=rw is not None,
  eta_true=float(np.linalg.norm(Ap@m0+g)/np.linalg.norm(m0)))
print(json.dumps(R["worked"],indent=1))

# figure: axis widths
fig,axs=plt.subplots(1,2,figsize=(7.2,3.1))
x=np.arange(3); wdt=0.36
axs[0].bar(x-wdt/2,W0,wdt,color=BL,label="norm bound only (k = 0)")
axs[0].bar(x+wdt/2,W1,wdt,color=GR,label="plus one preserved row (k = 1)")
axs[0].set_xticks(x); axs[0].set_xticklabels(["m1","m2","m3"]); axs[0].set_ylabel("width of the reference set along the axis")
axs[0].legend(frameon=False,fontsize=7)
# right: reference and plug-in coordinates
axs[1].bar(x-wdt/2,mh,wdt,color="#999",label="plug-in point")
axs[1].bar(x+wdt/2,m0,wdt,color=OR,label="reference (unknown)")
axs[1].set_xticks(x); axs[1].set_xticklabels(["m1","m2","m3"]); axs[1].set_ylabel("coordinate value"); axs[1].legend(frameon=False,fontsize=7)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_c_widths.png",dpi=220); plt.close(fig)

# ---- cohort learning of the preserved left space (worked case) ----
p=3; n=60; sE=0.01
def person_delta():
    Dn=rng.normal(size=(p,p))*0.1; Dn[2,:]=0; return Dn
Ds=[person_delta() for _ in range(n)]
Dh=[d+sE*rng.normal(size=(p,p)) for d in Ds]
M=np.hstack(Ds); Mh=np.hstack(Dh); Nn=Mh.shape[1]
sv=np.linalg.svd(Mh,compute_uv=False); thr=sE*(np.sqrt(p)+np.sqrt(Nn))
U,_,_=np.linalg.svd(Mh); k_hat=int((sv<thr).sum()); r=p-k_hat
Lh=U[:,r:]; true=np.array([[0],[0],[1.0]])
sinT=float(np.linalg.norm((np.eye(p)-true@true.T)@Lh,2))
Enorm=float(np.linalg.norm(Mh-M,2)); bound_true=(Enorm+(sv[r] if r<p else 0))/sv[r-1]
bound_surr=(thr+(sv[r] if r<p else 0))/sv[r-1]
R["scree"]=dict(n=n,sigma_E=sE,sv=sv.tolist(),thr=float(thr),k_hat=k_hat,sinTheta=sinT,bound_with_true_E=float(bound_true),bound_with_noise_level=float(bound_surr),E_norm=Enorm)
print(R["scree"])
fig,ax_=plt.subplots(figsize=(3.6,3.0))
ax_.bar(range(1,p+1),sv,color=[BL,BL,OR][:p]); ax_.axhline(thr,color="#b30000",lw=1,ls="--")
ax_.text(1.6,thr*1.6,"noise level",color="#b30000",fontsize=7); ax_.set_yscale("log")
ax_.set_xticks(range(1,p+1)); ax_.set_xlabel("singular value index"); ax_.set_ylabel("singular value of the stacked\nestimated alterations")
fig.tight_layout(); fig.savefig(f"{OUT}/fig_c_scree.png",dpi=220); plt.close(fig)

# ---- Wedin-type bound check and dimension recovery ----
def trial(p,k,n,sE,scale=0.1):
    r=p-k
    Q,_=np.linalg.qr(rng.normal(size=(p,p))); Lt=Q[:,r:]; P=np.eye(p)-Lt@Lt.T
    Ds=[P@(rng.normal(size=(p,p))*scale) for _ in range(n)]
    M=np.hstack(Ds); Mh=M+sE*rng.normal(size=M.shape)
    U,sv,_=np.linalg.svd(Mh); N=M.shape[1]
    E=np.linalg.norm(Mh-M,2)
    Lh=U[:,r:]; st=np.linalg.norm(P@Lh,2)
    svfull=np.concatenate([sv,np.zeros(max(0,p-len(sv)))])
    b=(E+svfull[r])/sv[r-1]
    thr=1.05*sE*(np.sqrt(p)+np.sqrt(N))
    khat=int((svfull[:p]<thr).sum())
    return st,b,khat
chk=[];viol=0
for _ in range(3000):
    p_=int(rng.integers(3,9)); k_=int(rng.integers(1,p_-1)); n_=int(rng.integers(5,60)); sE_=10**rng.uniform(-3,-1)
    st,b,_=trial(p_,k_,n_,sE_)
    if b<1: 
        chk.append((st,b)); viol+= st>b+1e-12
chk=np.array(chk)
R["wedin"]=dict(trials=len(chk),violations=int(viol),median_ratio_actual_to_bound=float(np.median(chk[:,0]/chk[:,1])))
print(R["wedin"])
fig,ax_=plt.subplots(figsize=(3.6,3.2))
ax_.loglog(chk[:,1],chk[:,0],".",ms=2.5,color=BL,alpha=.5); lim=[chk.min()*0.8,1]
ax_.plot(lim,lim,"k--",lw=.8); ax_.set_xlabel("computed bound"); ax_.set_ylabel("actual sin of largest angle")
fig.tight_layout(); fig.savefig(f"{OUT}/fig_c_wedin.png",dpi=220); plt.close(fig)

# dimension recovery table, p=6, k=2
tab={}
for n_ in (5,10,20,50,100):
    for sE_ in (0.01,0.05,0.1):
        ok=0;T=300
        for _ in range(T):
            _,_,kh=trial(6,2,n_,sE_); ok+= kh==2
        tab[f"n={n_},sigma={sE_}"]=ok/T
R["dimension_recovery"]=dict(p=6,k=2,signal_scale=0.1,reps=300,table=tab); print(tab)

# ---- candidate ordering by minimal alteration ----
cand={}
for s_ in (0.05,0.1,0.2,0.5,1.0):
    ex=0;N_=1500; ex_true=0
    for _ in range(N_):
        S_=E.make_system(4,xi=0.2,preserved=())
        A_,Ap_,g_,m0_=S_["A"],S_["Ap"],S_["g"],S_["m0"]; rho_=S_["rho"]
        d=rng.normal(size=4); d/=np.linalg.norm(d); mp=m0_+s_*np.linalg.norm(m0_)*d
        eta=np.linalg.norm(Ap_@mp+g_)/np.linalg.norm(mp)
        ex+= eta>rho_; ex_true+= np.linalg.norm(Ap_@m0_+g_)/np.linalg.norm(m0_)>rho_*(1+1e-9)
    cand[str(s_)]=dict(frac_candidate_excluded=ex/N_,frac_truth_excluded=ex_true/N_)
R["candidate"]=cand; print(cand)
json.dump(R,open(f"{OUT}/results4.json","w"),indent=1)
