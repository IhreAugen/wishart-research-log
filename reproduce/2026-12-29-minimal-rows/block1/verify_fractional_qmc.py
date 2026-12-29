"""Non-certified numerical sanity tests, fixed before sampling.
Two independent estimators: raw determinant reweighting, Bartlett QR tilt.
Includes arbitrary affine offsets, fractional target exponents, and threshold f.
No assertion of pointwise monotonicity under QR coupling."""
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri,gammaincinv,gammaln
import json
def run(n,r,m,alpha,seed,power,offset_scale,shift_constant,noise=False):
    rng=np.random.default_rng(seed)
    L=rng.normal(size=(r,m))/np.sqrt(r)
    E=rng.normal(size=(n,m))*offset_scale
    pp=np.array(power)
    c=np.arange(m)*shift_constant/m
    # Deliberately deterministic offsets: this is stronger than centered regression.
    # Normalize norms to make the whole product well-scaled.
    norm=n*(np.sum(L**2,axis=0)+offset_scale**2)+c
    dim=n*r+r
    def H(A):
        X=A@L+E
        return np.prod(((np.sum(X**2,axis=1)+c)/norm)**pp,axis=1)
    ed=np.exp(np.sum(alpha*np.log(2)+gammaln((n-np.arange(r))/2+alpha)-gammaln((n-np.arange(r))/2)))
    records=[]
    for replicate in range(4):
        uu=qmc.Sobol(d=dim,scramble=True,seed=seed*10+replicate).random_base2(17)
        gauss=ndtri(uu[:,:n*r]).reshape(-1,n,r)
        Q,R=np.linalg.qr(gauss,mode="reduced")
        idx=np.arange(r)
        diag=R[:,idx,idx]
        sign=np.where(diag>=0,1.,-1.)
        Q=Q*sign[:,None,:]
        R=R*sign[:,:,None]
        d2=R[:,idx,idx]**2
        D=np.prod(d2,axis=1)
        G=2*gammaincinv(alpha,uu[:,n*r:]) # independent chi-square increment (2 alpha)
        R[:,idx,idx]=np.sqrt(d2+G)
        Atilt=Q@R
        h=H(gauss); ht=H(Atilt)
        wt=D**alpha/ed
        windicator=(D>=np.prod(n-np.arange(r))*0.6)
        records.append(dict(base=float(h.mean()),raw_tilt=float(np.mean(wt*h)),qr_tilt=float(ht.mean()),
            raw_weight_norm=float(wt.mean()),pointwise_smaller=float(np.mean(ht<h)),
            threshold_fraction=float(windicator.mean()),threshold_cond_mean=float(np.sum(h*windicator)/np.sum(windicator))))
    keys=records[0]
    summary={k:float(np.mean([z[k] for z in records])) for k in keys}
    summary["theta_max_rel_gap"]=max(abs(z["raw_tilt"]-z["qr_tilt"])/z["qr_tilt"] for z in records)
    summary["mean_rel_gap"]=abs(summary["raw_tilt"]-summary["qr_tilt"])/summary["qr_tilt"]
    summary["minrep_gain"]=min(z["qr_tilt"]-z["base"] for z in records)
    summary["minrep_threshold_gain"]=min(z["threshold_cond_mean"]-z["base"] for z in records)
    return dict(n=n,r=r,m=m,alpha=alpha,seed=seed,powers=power,offset_scale=offset_scale,shift_constant=shift_constant,records=records,summary=summary)
def main():
    cases=[
      (2,2,4,.35,203,[.25,.6,1.2,.9],.5,.4),
      (2,2,5,.75,204,[.4,.25,.9,.5,1.1],1.3,0.),
      (3,3,5,.45,207,[.15,.6,.7,1.2,.45],.8,.2),
      (4,4,4,.25,211,[.4,1.25,.75,.2],1.5,.1),
      (5,3,6,.5,212,[.2,.5,.7,.45,.9,.3],.3,.6),
      (6,5,3,.4,213,[.8,.3,1.2],1.2,0.),
      (3,2,5,.1,214,[.2,.4,.3,.5,.6],1.7,.4),
      (2,1,3,.5,215,[.25,.5,1.3],1.1,0.),
    ]
    out=[]
    for case in cases:
        z=run(*case);out.append(z)
        print(z["n"],z["r"],z["m"],z["summary"],flush=True)
    # No post-hoc tuning; compare independent estimates and preserve any mismatch.
    with open("verify_fractional_qmc.json","w") as f: json.dump(out,f,indent=2)
if __name__=="__main__":main()
