"""Numerical regression of analytic weak-correlation real-power theorem.
Sobol checks are not certificates. All tilted moments are computed independently
from four real rows; no use of scalar Laplace formula/positive integer expansion.
"""
import numpy as np
from scipy.special import ndtri,logsumexp
from scipy.stats import qmc
import json
from pathlib import Path
def one(p,q,rho,M,seed,pow2):
    z=ndtri(qmc.Sobol(8,scramble=True,seed=seed).random_base2(pow2)).reshape(-1,4,2)
    X=z[:,:,0].copy();Y=rho*z[:,:,0]+np.sqrt(1-rho*rho)*z[:,:,1]
    X[:,:2]+=np.asarray(M)[:,0];Y[:,:2]+=np.asarray(M)[:,1]
    R=np.sum(X*X,axis=1);S=np.sum(Y*Y,axis=1)
    a=(p-1)*np.log(R)+(q-1)*np.log(S)
    w=np.exp(a-logsumexp(a))
    r=w@R;s=w@S
    D=np.array([[s/q-2,2*rho],[2*rho,r/p-2]])
    return dict(r=float(r),s=float(s),r_excess=float(r-2*(p+1)),s_excess=float(s-2*(q+1)),eig=float(np.linalg.eigvalsh(D)[0]))
def run():
    rng=np.random.default_rng(281226)
    cases=[]
    for i in range(24):
        p=float(rng.uniform(1.05,3.4));q=float(rng.uniform(1.08,3.6))
        frac=[.15,.6,.98,1][i%4];rho=float((-1)**i*frac/np.sqrt(p*q))
        M=rng.normal(size=(2,2))*[.3,1.2,2.5][i%3]
        if i%6==0:M*=0
        if i%8==0:M[1]=0
        r1=one(p,q,rho,M,1024+i,16);r2=one(p,q,rho,M,2048+i,18)
        # Central cases can be near equality numerically but positive correlation adds margin.
        # Never treat these approximate checks as proof.
        cases.append(dict(p=p,q=q,rho=rho,M=M.tolist(),pq_rho2=p*q*rho*rho,small=r1,refined=r2))
    ans=dict(seed=281226,cases=cases,min_refined_r_excess=min(c['refined']['r_excess'] for c in cases),min_refined_s_excess=min(c['refined']['s_excess'] for c in cases),min_refined_eig=min(c['refined']['eig'] for c in cases),max_eig_replay_difference=max(abs(c['refined']['eig']-c['small']['eig']) for c in cases))
    Path(__file__).with_name('verify_weak_region.json').write_text(json.dumps(ans,indent=2)+'\n')
    print({k:v for k,v in ans.items() if k!='cases'})
if __name__=='__main__':run()
