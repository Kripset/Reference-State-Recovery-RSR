import json,numpy as np
src=open('exp12.py').read().split("res={}; K=1500")[0]
exec(src)
K=1500
def person_gen(N,seed):
    r_=np.random.default_rng(seed); out=[]
    while len(out)<N:
        zt=np.exp(r_.normal(0,0.10,3)); u=r_.beta(2,3)*0.95+0.02
        qh=(p1*zt[0],p3*zt[1],gam*zt[2]); qa=(qh[0],qh[1]*(1-0.5*u),qh[2]*(1-0.6*u))
        try: m0,_=true_eq(*qh); ma,dc=true_eq(*qa)
        except ValueError: continue
        out.append(dict(u=u,m0=m0,ma=ma,dec=dc))
    return out
def interval(nm,cols,r,rr):
    obs=dict(G=np.log(r['ma'][0])+rr.normal(0,sig['G']),I=np.log(r['ma'][2])+rr.normal(0,sig['I']),
             X=np.log(r['ma'][1])+rr.normal(0,sig['X']),D=np.log(r['dec'])+rr.normal(0,sig['D']))
    q=np.array([obs[c]/(2*sig[c]) for c in cols[0]]); _,idx=trees[nm].query(q,k=K)
    return np.quantile(G0[idx],[0.025,0.975]), np.quantile(I0[idx],[0.025,0.975])
cal=person_gen(400,1201); test=recs; rr=np.random.default_rng(1202)
out={}
for nm,cols in sets.items():
    sc=[];sci=[]
    for r in cal:
        (lo,hi),(l2,h2)=interval(nm,cols,r,rr)
        sc.append(max(lo-r['m0'][0],r['m0'][0]-hi)); sci.append(max(l2-r['m0'][2],r['m0'][2]-h2))
    nc=len(sc); lvl=min(1,np.ceil((nc+1)*0.95)/nc); qG=float(np.quantile(sc,lvl)); qI=float(np.quantile(sci,lvl))
    cov=[];wid=[];covI=[];ter={0:[],1:[],2:[]}
    for r in test:
        (lo,hi),(l2,h2)=interval(nm,cols,r,rr)
        lo-=qG; hi+=qG; ok=lo<=r['m0'][0]<=hi; cov.append(ok); w=(hi-lo)/r['ma'][0]; wid.append(w)
        covI.append((l2-qI)<=r['m0'][2]<=(h2+qI))
        k=0 if r['u']<.33 else (1 if r['u']<.66 else 2); ter[k].append((ok,w,abs(r['ma'][0]-r['m0'][0])/r['m0'][0]*100,r['m0'][0],r['ma'][0],lo,hi))
    if nm=='plus decay rate and X': BEST=[t for k in range(3) for t in ter[k]]
    out[nm]=dict(q_calibration_G=qG,coverage_G=float(np.mean(cov)),coverage_I=float(np.mean(covI)),median_rel_width_G=float(np.median(wid)),
        by_tercile=[dict(coverage=float(np.mean([t[0] for t in ter[k]])),median_width=float(np.median([t[1] for t in ter[k]])),
                         plugin_median_err=float(np.median([t[2] for t in ter[k]]))/100) for k in range(3)])
out['n_calibration']=len(cal); out['n_test']=len(test)
json.dump(out,open('out/results13.json','w'),indent=1); print(json.dumps(out,indent=1))

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
r12=json.load(open('out/results12.json'))
B=np.array([(t[3],t[4],t[5],t[6]) for t in BEST]); o=np.argsort(B[:,1]/B[:,0]); sel=o[::5][:100]; x=np.arange(len(sel))
fig,ax=plt.subplots(1,2,figsize=(10,3.9))
ax[0].fill_between(x,B[sel,2]/B[sel,0],B[sel,3]/B[sel,0],color='#9db8d6',alpha=.65,label='calibrated 95% interval')
ax[0].plot(x,B[sel,1]/B[sel,0],'.',color='#8b4a1f',ms=4,label='current state (plug-in)')
ax[0].axhline(1,color='k',lw=.8,ls=':',label='true healthy value')
ax[0].set_xlabel('held-out persons, sorted by size of the glucose shift');ax[0].set_ylabel('glucose / true healthy glucose');ax[0].legend(fontsize=7,frameon=False)
ax[0].set_title('Structural channel with calibration',fontsize=10)
k='plus decay rate and X'
labs=['before\ncalibration','after\ncalibration']
cv=[r12['results'][k]['coverage_G']*100,out[k]['coverage_G']*100]; wv=[r12['results'][k]['median_rel_width_G']*100,out[k]['median_rel_width_G']*100]
ax[1].bar(range(2),cv,color=['#b33','#2a8c7a'],width=.5); ax[1].axhline(95,color='k',lw=.8,ls='--')
for i,(c,w) in enumerate(zip(cv,wv)): ax[1].text(i,c+1.5,f"coverage {c:.0f}%\nwidth {w:.0f}%",ha='center',fontsize=8)
ax[1].set_xticks(range(2));ax[1].set_xticklabels(labs);ax[1].set_ylim(0,125);ax[1].set_ylabel('coverage of healthy glucose (%)')
ax[1].set_title('Held-out coverage, nominal 95% (dashed)',fontsize=10)
for a_ in ax:
    for s_ in('top','right'):a_.spines[s_].set_visible(False)
plt.tight_layout();plt.savefig('out/fig_channel.png',dpi=200)
