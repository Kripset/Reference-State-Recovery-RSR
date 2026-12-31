import json,sys
sys.argv=['x']
exec(open('exp9.py').read().split("grid={}")[0])
from scipy.integrate import solve_ivp
from scipy.linalg import logm
from scipy.spatial import cKDTree
rg=np.random.default_rng(11)
out={}
# ---------- (A) structure known: equilibrium in closed form, ABC over cohort prior
def eq_vec(a1,a3,g,pf=1.0):
    k=a3*g/(n*p2)
    a=k; b=a1-k*h; c=-P*pf
    G=(-b+np.sqrt(b*b-4*a*c))/(2*a)
    X=k*(G-h); I=Ib+g*(G-h)/n
    return np.stack([G,X,I],axis=-1)
NP=1_000_000
z=np.exp(rg.normal(0,0.10,(NP,3))); U=rg.beta(2,3,NP)*0.95+0.02
qh=np.stack([p1*z[:,0],p3*z[:,1],gam*z[:,2]],1)
M0=eq_vec(qh[:,0],qh[:,1],qh[:,2])
MA=eq_vec(qh[:,0],qh[:,1]*(1-0.6*U),qh[:,2]*(1-0.5*U))
sc=np.diag(m0); 
tree=cKDTree(MA/m0)
cov=[];wG=[];nacc=[]
for r in test[:400]:
    ma=r['ma']; m0t=r['m0']                       # scaled by m0 (healthy mean equilibrium)
    idx=tree.query_ball_point(ma,r=0.01*np.sqrt(3))  # about 1% measurement tolerance per variable
    nacc.append(len(idx))
    if len(idx)<20: cov.append(np.nan); wG.append(np.nan); continue
    S=M0[idx]/m0; lo=np.quantile(S,0.025,axis=0); hi=np.quantile(S,0.975,axis=0)
    cov.append(bool(np.all((m0t>=lo)&(m0t<=hi)))); wG.append(float((hi[0]-lo[0])/ma[0]))
cov=np.array(cov,float); wG=np.array(wG)
out['structure_known']=dict(n_eval=int(np.sum(~np.isnan(cov))),coverage_95interval=float(np.nanmean(cov)),
   median_rel_width_glucose=float(np.nanmedian(wG)),median_accepted=int(np.median(nacc)),
   median_rel_distance_m0_to_ma=float(np.median([np.linalg.norm(r['m0']-r['ma'])/np.linalg.norm(r['ma']) for r in test[:400]])))
# ---------- (B) identification from noisy time series
def simulate(q,m_init,T=180.0,ns=13):
    t=np.linspace(0,T,ns)
    s=solve_ivp(lambda tt,m:f(m,q),(0,T),m_init,t_eval=t,rtol=1e-8,atol=1e-10)
    return s.y.T
def estimate_A(q,noise,rng,nexp=12,dt=15.0,ns=13):
    meq=eq(q); Ssc=np.diag(meq)
    X0=[];X1=[]
    for _ in range(nexp):
        d=np.zeros(3); d[0]=rng.uniform(-.15,.15); d[2]=rng.uniform(-.15,.15)
        tr=simulate(q,meq*(1+d),T=dt*(ns-1),ns=ns)
        tr=tr*(1+rng.normal(0,noise,tr.shape))
        X0.append(tr[:-1]);X1.append(tr[1:])
    base=meq*(1+rng.normal(0,noise,(10,3))); mhat=base.mean(0)
    Y0=(np.vstack(X0)-mhat)/mhat; Y1=(np.vstack(X1)-mhat)/mhat
    Phi=np.linalg.lstsq(Y0,Y1,rcond=None)[0].T
    A=np.real(logm(Phi))/dt
    return A,mhat
res={}
sub=[r for r in test[:150]]
qs=[]
rg2=np.random.default_rng(12)
for noise in (0.01,0.03):
    errA=[];errM=[];sg=[]
    for _ in range(100):
        u=rg2.beta(2,3)*0.95+0.02
        qh_,qa_=person(rg2,u)
        # estimate in variables scaled by the person's own equilibrium, then rescale to the group scaling
        Aest,mhat=estimate_A(qa_,noise,rg2)
        mtrue=eq(qa_)
        # convert estimated (own-scale) matrix to group scale for comparison
        Dm=np.diag(mtrue/m0); Aest_g=np.linalg.inv(Dm)@Aest@Dm
        Atrue_g=np.linalg.inv(Dm)@(np.diag(1/mtrue)@jac(mtrue,qa_)@np.diag(mtrue))@Dm
        errA.append(np.linalg.norm(Aest_g-Atrue_g,2)); sg.append(np.linalg.svd(Atrue_g,compute_uv=False).min())
        errM.append(np.linalg.norm(mhat-mtrue)/np.linalg.norm(mtrue))
    res[f"noise={noise}"]=dict(median_matrix_error=float(np.median(errA)),q90_matrix_error=float(np.quantile(errA,.9)),
        median_sigma_min=float(np.median(sg)),median_error_over_sigma_min=float(np.median(np.array(errA)/np.array(sg))),
        median_equilibrium_error=float(np.median(errM)))
out['identification']=res
json.dump(out,open('out/results11.json','w'),indent=1); print(json.dumps(out,indent=1))
