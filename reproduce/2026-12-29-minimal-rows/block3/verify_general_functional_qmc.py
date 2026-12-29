"""Frozen non-power f diagnostic: raw Gaussian Laplace measures versus the
posterior mixed determinant identity, plus first-separation tail moment ratios.
Floating Sobol comparisons are not a certificate."""
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri
from scipy.linalg import eigvalsh
import json, math
rng=np.random.default_rng(29122903)
def det_gram(x):return np.maximum(np.linalg.det(np.swapaxes(x,1,2)@x),0)
def ec(C,K,k,r):
    lam=eigvalsh(K,C);assert lam.min()>-1e-8;lam=np.maximum(lam,0)
    poly=np.array([1.]);
    for x in lam:poly=np.convolve(poly,np.array([1.,x]))
    return np.linalg.det(C)*poly[:min(r,k)+1]
def make(n,r,k,zero):
    l=rng.normal(0,.6,(r,k+1));R=rng.normal(0,.4,(k+1,k+1));C=R@R.T+np.eye(k+1)*.35
    if zero:l[:,-1]=0
    c=C[-1,-1]+l[:,-1]@l[:,-1];a=1/np.sqrt(c);l[:,-1]*=a;C[:,-1]*=a;C[-1,:]*=a
    return l,C
cases=[(2,2,2,False),(3,2,3,False),(3,3,2,False),(4,3,4,False),(5,4,3,False),(3,3,3,True)]
def run(n,r,k,zero,L,C,bits=16,seeds=range(460,464)):
    S=C+L.T@L;s=.2;rho=C[-1,-1];g=(1+2*rho*s)/(1+2*s);u=1/(1+2*s)
    C0=C[:-1,:-1]-2*s/(1+2*rho*s)*np.outer(C[:-1,-1],C[:-1,-1]);B0=S[:-1,:-1]-2*s/(1+2*s)*np.outer(S[:-1,-1],S[:-1,-1]);co=ec(C0,B0-C0,k,r)
    c=np.array([math.prod(n-i-j for j in range(k-i)) for i in range(len(co))]);threshold=.5*math.prod(range(n-r+1,n+1));sd=np.linalg.cholesky(C)
    obs=[]
    for seed in seeds:
        q=qmc.Sobol(n*(r+k+1),scramble=True,seed=seed).random_base2(bits)
        v=ndtri(np.clip(q,2**-54,1-2**-54)).reshape(-1,n,r+k+1);A=v[:,:,:r];T=A@L+v[:,:,r:]@sd.T;R=(T[:,:,-1]**2).sum(axis=1);D=det_gram(A);B=det_gram(T[:,:,:k]);f=(D>threshold);H=B*(1+R**1.5)**.6
        post=(g*D>threshold);mj=[float(np.mean(post))]+[float(np.mean(post*det_gram(A[:,:,:j]))) for j in range(1,len(co))]
        raw=float(np.mean(f*B*np.exp(-s*R)));pred=float(u**(n/2)*np.dot(c*co,mj));ratio=float(np.mean(H*f)/(np.mean(H)*np.mean(f)))
        obs.append(dict(seed=seed,raw=raw,posterior=pred,ratio=ratio,first_tail_probability=float(np.mean(f))))
    raw=np.mean([o['raw'] for o in obs]);pred=np.mean([o['posterior'] for o in obs]);ratio=np.mean([o['ratio'] for o in obs]);return dict(n=n,r=r,k=k,zero_scalar_loading=zero,L=L.tolist(),C=C.tolist(),threshold=threshold,records=obs,posterior_relative_discrepancy=float(abs(raw-pred)/pred),mean_separation_ratio=float(ratio))
if __name__=='__main__':
    import sys
    if '--refine' in sys.argv:
        base=json.load(open('verify_general_functional_qmc.json'))
        old=max(base,key=lambda v:v['posterior_relative_discrepancy'])
        o=run(old['n'],old['r'],old['k'],old['zero_scalar_loading'],np.array(old['L']),np.array(old['C']),bits=19,seeds=range(470,476))
        json.dump(o,open('verify_general_functional_qmc_refine.json','w'),indent=2)
        print('refinement',o['posterior_relative_discrepancy'],o['mean_separation_ratio'],flush=True);sys.exit(0)
    out=[]
    for n,r,k,z in cases:
        L,C=make(n,r,k,z);res=run(n,r,k,z,L,C);out.append(res);print(n,r,k,z,'rel identity discrepancy',res['posterior_relative_discrepancy'],'sep ratio',res['mean_separation_ratio'],flush=True)
    with open('verify_general_functional_qmc.json','w') as f:json.dump(out,f,indent=2)
