import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
OUT="out"
C={"ref":"#2B5D8F","ad":"#C9722A","set":"#4C9A2A","bad":"#B03A2E","gray":"#777777"}

def sig(M): return np.linalg.svd(M,compute_uv=False)
def stable(rng,p):
    while True:
        A=-(np.eye(p)*rng.uniform(0.8,1.6)+0.5*rng.standard_normal((p,p)))
        if np.all(np.linalg.eigvals(A).real<-0.3): return A
def ellipsoid(Ap,g,rho):
    L=Ap.T@Ap-rho**2*np.eye(len(g)); Li=np.linalg.inv(L)
    c=-Li@Ap.T@g; R2=c@L@c-g@g
    return c,R2,Li   # {m: (m-c)^T L (m-c) <= R2}
def extents(Ap,g,rho):
    c,R2,Li=ellipsoid(Ap,g,rho); h=np.sqrt(R2*np.diag(Li)); return c,h
res={}

# ---------- Fig A: residual field and set geometry, one person ----------
rng=np.random.default_rng(11)
A=np.array([[-1.2,0.5],[-0.3,-1.0]]); g=np.array([1.0,1.4]); m0=-np.linalg.solve(A,g)
D=np.array([[0.30,-0.10],[0.12,0.22]]); Ap=A+D; ma=-np.linalg.solve(Ap,g); mh=ma
rho=sig(D)[0]; xi=rho/sig(Ap)[-1]
c,R2,Li=ellipsoid(Ap,g,rho); ev,evec=np.linalg.eigh(Li)
fig,ax=plt.subplots(1,2,figsize=(9.4,4.3))
a=ax[0]
xs=np.linspace(0.2,3.2,16); ys=np.linspace(0.0,3.0,16)
X,Y=np.meshgrid(xs,ys); U=Ap[0,0]*X+Ap[0,1]*Y+g[0]; V=Ap[1,0]*X+Ap[1,1]*Y+g[1]
a.quiver(X,Y,U,V,color="#BBBBBB",angles="xy",scale_units="xy",scale=4,width=0.004)
ang=np.degrees(np.arctan2(evec[1,-1],evec[0,-1]))
a.add_patch(Ellipse(c,2*np.sqrt(R2*ev[-1]),2*np.sqrt(R2*ev[0]),angle=ang,fc="#4C9A2A33",ec=C["set"],lw=1.5))
r0=Ap@m0+g
a.annotate("",xy=m0+r0*0.5,xytext=m0,arrowprops=dict(arrowstyle="-|>",color=C["bad"],lw=2.2,mutation_scale=14))
a.plot(*m0,"o",color=C["ref"],ms=7,label="reference $m_0$ (unobserved)")
a.plot(*mh,"s",color=C["ad"],ms=7,label=r"plug-in point $\hat m_0=-A'^{-1}g$")
a.set_xlim(0.2,3.2);a.set_ylim(0.0,3.0);a.set_aspect("equal")
a.set_xlabel("state 1");a.set_ylabel("state 2");a.legend(loc="lower right",fontsize=7.5,frameon=True,framealpha=0.9)
a.set_title("Residual field $r(m)=A'm+g$ and the reference set",fontsize=9.5)
a.text(m0[0]-0.95,m0[1]+0.45,"$r(m_0)=\\Delta m_0$\n(red arrow, half length)",color=C["bad"],fontsize=8)
res["A"]={"xi":float(xi),"m0":m0.tolist(),"plug_in":mh.tolist(),"m0_inside":bool((m0-c)@(Ap.T@Ap-rho**2*np.eye(2))@(m0-c)<=R2+1e-12),
          "residual_at_plugin":float(np.linalg.norm(Ap@mh+g))}


# population panel: many people, different constitutions
rng=np.random.default_rng(21); N=300; p=2; rows=[]
for k in range(N):
    A_=stable(rng,p); g_=np.abs(rng.standard_normal(p))*0.6+0.7
    D_=rng.standard_normal((p,p)); D_*=rng.uniform(0.15,0.30)*sig(A_+0*D_)[-1]/sig(D_)[0]*0.9
    Ap_=A_+D_
    if sig(Ap_)[-1]<=0 or np.max(np.linalg.eigvals(Ap_).real)>=-0.05: continue
    m0_=-np.linalg.solve(A_,g_); mp_=-np.linalg.solve(Ap_,g_); rho_=sig(D_)[0]
    if rho_/sig(Ap_)[-1]>=0.5: continue
    c_,R2_,Li_=ellipsoid(Ap_,g_,rho_); L_=Ap_.T@Ap_-rho_**2*np.eye(p)
    rows.append((m0_,mp_,c_,R2_,Li_,bool((m0_-c_)@L_@(m0_-c_)<=R2_+1e-12)))
M0=np.array([r[0] for r in rows]); MP=np.array([r[1] for r in rows]); mean=M0.mean(0)
e_plug=np.linalg.norm(MP-M0,axis=1); e_mean=np.linalg.norm(M0-mean,axis=1)
cover=np.mean([r[5] for r in rows])
a=ax[1]
a.scatter(M0[:,0],M0[:,1],s=7,color=C["ref"],alpha=0.45,label="individual references $m_{0,i}$")
for r in [q for q in rows if -0.5<q[0][0]<4 and -0.6<q[0][1]<3.6][:14]:
    c_,R2_,Li_=r[2],r[3],r[4]; ev_,evec_=np.linalg.eigh(Li_)
    a.add_patch(Ellipse(c_,2*np.sqrt(R2_*ev_[-1]),2*np.sqrt(R2_*ev_[0]),angle=np.degrees(np.arctan2(evec_[1,-1],evec_[0,-1])),fc="none",ec=C["set"],lw=0.9))
a.plot(*mean,"*",ms=14,color=C["bad"],label="cohort mean")
a.set_xlim(-0.5,4.0);a.set_ylim(-0.6,3.6)
n_out=int(np.sum((M0[:,0]<-0.5)|(M0[:,0]>4.0)|(M0[:,1]<-0.6)|(M0[:,1]>3.6)))
a.text(3.95,-0.5,f"{n_out} of {len(M0)} references lie outside this window",ha="right",fontsize=7.5,color=C['gray'])
a.set_xlabel("state 1");a.set_ylabel("state 2");a.legend(fontsize=7.5,frameon=False,loc="upper right")
a.set_title("People differ; each set stays with its person",fontsize=9.5)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_field.png",dpi=220); plt.close(fig)
res["C"]={"n":len(rows),"coverage_of_m0":float(cover),"median_err_plugin":float(np.median(e_plug)),"median_err_cohort_mean":float(np.median(e_mean)),
          "ratio_median":float(np.median(e_plug)/np.median(e_mean)),"frac_plugin_closer":float(np.mean(e_plug<e_mean)),
          "median_set_halfwidth_vs_spread":float(np.median([np.sqrt(r[3]*np.max(np.linalg.eigvalsh(r[4]))) for r in rows])/np.mean(np.std(M0,axis=0)))}

# ---------- Fig B: single-person simulated trajectory ----------
rng=np.random.default_rng(5)
p=3; A=stable(rng,p); g=np.abs(rng.standard_normal(p))+0.8; m0=-np.linalg.solve(A,g)
G=0.5*rng.standard_normal((p,p))/np.sqrt(p); G*=0.05/sig(G)[0]     # per-year drift of coefficients
t_on=0.0; T=np.linspace(-6,12,181); noise=0.02*np.linalg.norm(m0)
idx=0; rows=[]
for t in T:
    s=max(t,0); Ap=A+s*G
    if t>=0:
        mt=-np.linalg.solve(Ap,g)
        rho=s*sig(G)[0]; xi=rho/sig(Ap)[-1]
        if xi<0.7:
            c,h=extents(Ap,g,rho); rows.append((t,mt[idx],c[idx]-h[idx],c[idx]+h[idx],xi, np.all(np.abs(m0-c)<=h+1e-9) ))
        else: rows.append((t,mt[idx],np.nan,np.nan,xi,False))
rows=np.array(rows,float)
ok=rows[:,4]<0.7
tobs=np.arange(-6,12.01,0.5); 
fig,ax=plt.subplots(1,2,figsize=(9.4,3.9),gridspec_kw={"width_ratios":[1.35,1]})
a=ax[0]
pre=tobs[tobs<0]; a.plot(pre,m0[idx]+noise*rng.standard_normal(len(pre)),"o",ms=3,color=C["gray"],label="pre-onset readings (not used)")
a.plot(rows[:,0],rows[:,1],color=C["ad"],lw=2,label="adapted state $m_a(s)$ (observed)")
a.fill_between(rows[ok,0],rows[ok,2],rows[ok,3],color=C["set"],alpha=0.25,label="reference set, coordinate 1 (norm class)")
a.axhline(m0[idx],color=C["ref"],ls="--",lw=1.4,label="true $m_0$ (known only in simulation)")
a.axvline(0,color="k",lw=0.6); a.set_ylim(0,5); a.text(0.2,4.6,"onset",fontsize=8)
a.set_xlabel("years from onset"); a.set_ylabel("state 1 (arbitrary units)"); a.legend(fontsize=7,frameon=False,loc="upper left",bbox_to_anchor=(0,0.93))
a.set_title("One simulated person",fontsize=9.5)
a=ax[1]
w=(rows[ok,3]-rows[ok,2]); a.plot(rows[ok,0],w/abs(m0[idx]),color=C["set"],lw=2)
a.text(0.03,0.93,"drawn while $\\xi<0.7$; the set is unbounded\nas $\\xi\\to1$ (about year "+f"{rows[rows[:,4]>=1,0][0]:.0f}"+")",transform=a.transAxes,fontsize=8,color=C["bad"],va="top")
a.set_xlabel("years from onset");a.set_ylabel("set width / $|m_{0,1}|$");a.set_title("Width grows with time since onset",fontsize=9.5)
fig.tight_layout(); fig.savefig(f"{OUT}/fig_traj.png",dpi=220); plt.close(fig)
res["B"]={"all_covered":bool(np.all(rows[ok,5]==1)),"n_post_points":int(ok.sum()),"xi_critical_year":float(rows[~ok,0][0]) if (~ok).any() else None,
          "width_rel_at_1y":float(((rows[:,3]-rows[:,2])/abs(m0[idx]))[np.argmin(abs(rows[:,0]-1))]),
          "width_rel_at_5y":float(((rows[:,3]-rows[:,2])/abs(m0[idx]))[np.argmin(abs(rows[:,0]-5))])}
json.dump(res,open(f'{OUT}/results5.json','w'),indent=1)
print(json.dumps(res,indent=1))
