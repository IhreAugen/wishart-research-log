"""Noncertified direct vs factored independent-QMC replay of shared-column theorem.
Positive full-covariance perturbations are recorded as diagnostics only."""
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri,gammaln
import json

def moments(A,B,Z,alpha,p,h):
    da=np.maximum(np.linalg.det(A.transpose(0,2,1)@A),0)
    db=np.maximum(np.linalg.det(B.transpose(0,2,1)@B),0)
    R=np.sum(Z*Z,axis=1)
    u=da**alpha;v=db**p*R**h
    return np.array([u.mean(),v.mean(),(u*v).mean()])
def volmoment(N,k,s):
    df=np.arange(N,N-k+1,-1,dtype=float) # N,...,N-k+2 total k-1
    return np.exp(np.sum(s*np.log(2)+gammaln(df/2+s)-gammaln(df/2)))
def run(N,k,alpha,p,h,load,seed,pow2=17,scrambles=4):
    # controls for signed triple covariance-load: a,b are independent standard residuals
    # with residual corr s0 and scalar means on the same first column.
    s0,l1,l2=load
    C=np.array([[1+l1*l1,s0+l1*l2,l1],[s0+l1*l2,1+l2*l2,l2],[l1,l2,1.]])
    L=np.linalg.cholesky(C)
    dim=N*(2*(k-1)+3);records=[];m=N-k+1
    for it in range(scrambles):
        v=ndtri(np.clip(qmc.Sobol(d=dim,scramble=True,seed=seed*10+it).random_base2(pow2),2**-31,1-2**-31))
        G=v[:,:N*(k-1)].reshape(-1,N,k-1)
        H=v[:,N*(k-1):2*N*(k-1)].reshape(-1,N,k-1)
        coeff=v[:,2*N*(k-1):].reshape(-1,N,3)@L.T
        ac=coeff[:,:,:1];bc=coeff[:,:,1:2];Z=coeff[:,:,2]
        A=np.concatenate((G,ac),axis=2)
        B=np.concatenate((G,bc),axis=2)
        raw=moments(A,B,Z,alpha,p,h)
        # independent factorization through first m coordinates of a new triple and
        # scalar remainder. For m=1 no conditional volume simulation needed.
        z=ndtri(np.clip(qmc.Sobol(d=N*3,scramble=True,seed=seed*20+it).random_base2(pow2),2**-31,1-2**-31)).reshape(-1,N,3)@L.T
        av=np.sum(z[:,:m,0]**2,axis=1)**alpha
        bv=np.sum(z[:,:m,1]**2,axis=1)**p*np.sum(z[:,:,2]**2,axis=1)**h
        fact=np.array([av.mean()*volmoment(N,k,alpha),bv.mean()*volmoment(N,k,p),(av*bv).mean()*volmoment(N,k,alpha+p)])
        # B's shared column is replaced by 0.98*G+sqrt(1-0.98²)*independent H,
        # giving a strictly positive definite full covariance.
        Bnear=np.concatenate((.98*G+np.sqrt(1-.98**2)*H,bc),axis=2)
        near=moments(A,Bnear,Z,alpha,p,h)
        records.append([list(raw),list(fact),list(near)])
    avg=np.mean(records,axis=0)
    ratio=avg[:,2]/(avg[:,0]*avg[:,1])
    return dict(N=N,k=k,alpha=alpha,p=p,h=h,load=load,
        raw_factored_max_relative=float(np.max(np.abs(avg[0]/avg[1]-1))),ratios=list(ratio),replicates=records)
def main():
    out=[]
    for case in [(2,2,.35,.7,1.4,(.9,.7,-.6),440),(2,2,1.4,2.1,.7,(.1,1.2,-.9),441),
                 (3,3,.55,1.35,1.7,(.95,.3,-.4),442),(4,3,1.3,.8,.4,(.4,.8,-.2),443)]:
        z=run(*case);out.append(z);print(z["N"],z["alpha"],z["p"],z["raw_factored_max_relative"],z["ratios"],flush=True)
    with open("verify_shared_boundary.json","w") as f:json.dump(out,f,indent=2)
if __name__=="__main__":main()
