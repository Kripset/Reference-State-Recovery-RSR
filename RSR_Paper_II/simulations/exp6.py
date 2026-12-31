import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False})
# sanity: complex stability radius <= sigma_min
rng=np.random.default_rng(3); bad=0
for _ in range(300):
    A=-(np.eye(4)*rng.uniform(.8,1.6)+.5*rng.standard_normal((4,4)))
    if np.max(np.linalg.eigvals(A).real)>=-0.05: continue
    rc=min(np.linalg.svd(1j*w*np.eye(4)-A,compute_uv=False)[-1] for w in np.linspace(-8,8,1601))
    bad+= rc>np.linalg.svd(A,compute_uv=False)[-1]+1e-9
print("violations of r_C<=sigma_min:",bad)
xi_t=0.2
fig,ax=plt.subplots(1,2,figsize=(9.6,4.1),gridspec_kw={"width_ratios":[1.1,1]})
a=ax[0]
x=np.logspace(-1,2,300); y=np.logspace(np.log10(0.02),np.log10(1.4),300); X,Y=np.meshgrid(x,y)
with np.errstate(all="ignore"):
    Z=X*np.log(Y/(Y-xi_t))
Z=np.where(Y>xi_t,Z,np.nan)
cs=a.contourf(X,Y,np.log10(Z),levels=np.arange(-1,3.01,0.5),cmap="Greens",alpha=0.85)
cl=a.contour(X,Y,np.log10(Z),levels=[0,1,2],colors="k",linewidths=0.6)
a.clabel(cl,fmt={0:"1",1:"10",2:"100"},fontsize=7)
a.axhspan(0,xi_t,color="#4C9A2A",alpha=0.12)
a.text(3,0.035,"guarantee holds at all times",fontsize=7.5,color="#2f6b18")
a.axhspan(1,1.4,color="#B03A2E",alpha=0.25); a.text(0.12,1.1,r"$\rho_\infty\geq\sigma$: set unbounded, not Hurwitz-safe",fontsize=7.5,color="#7b241c")
xx=np.logspace(-1,2,200); a.fill_between(xx,np.minimum(xx,1.4),1.4,where=(xx<1.4),color="#777777",alpha=0.28); a.plot(xx,xx,"k-",lw=0.9); a.plot(xx,0.1*xx,"k--",lw=0.8); a.text(0.115,0.17,r"$\dot\rho_{max}/\sigma^2=1$",fontsize=7.5,rotation=40); a.text(0.8,0.058,r"$=0.1$",fontsize=7.5,rotation=40)
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(0.1,100); a.set_ylim(0.02,1.4)
a.set_xlabel(r"$\theta\sigma$  (growth time in relaxation units)"); a.set_ylabel(r"$\rho_\infty/\sigma$")
a.set_title(r"Guaranteed horizon $s_g/\tau_{relax}$, $\alpha=1$, $\xi_\tau=0.2$",fontsize=9.5)
cb=fig.colorbar(cs,ax=a,pad=0.02); cb.set_label(r"$\log_{10}(s_g/\tau_{relax})$",fontsize=8)
b=ax[1]
s=np.logspace(-1,3,300)
for xi,lab,c in [(0.2,r"$\xi=0.2$ (relative width 0.5)","#4C9A2A"),(1/3,r"$\xi=1/3$ (width 1)","#C9722A"),(1.0,r"$\xi=1$ (unbounded)","#B03A2E")]:
    b.plot(s,xi/s,color=c,label=lab)
b.axhspan(1,10,color="#777777",alpha=0.25); b.text(0.12,2,r"$\Psi\geq1$: equilibrium reading invalid",fontsize=7.5)
b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(0.1,1000); b.set_ylim(1e-4,10)
b.plot([10],[0.02],"o",mfc="none",color="k"); b.annotate("assumed example\n(not an estimate)",(10,0.02),xytext=(30,0.0015),fontsize=7.5)
b.set_xlabel(r"time since onset in relaxation units, $s/\tau_{relax}$"); b.set_ylabel(r"alteration number $\Psi=\|G\|/\sigma^2$")
b.set_title(r"Constant drift: where $\xi=\Psi s/\tau_{relax}$ stays small",fontsize=9.5)
b.legend(fontsize=7.5,frameon=False,loc="lower left")
fig.tight_layout(); fig.savefig("out/fig_params.png",dpi=220)
