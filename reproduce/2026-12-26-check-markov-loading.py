"""Independent Bartlett-tilt vs raw determinant benchmark for Gaussian Markov loading."""
import itertools, math, json
import numpy as np
from scipy.special import ndtri, gammaln
from scipy.stats import qmc, chi2

def gram_det(x):
    # SVD product avoids determinant sign loss in near-singular square cases.
    return np.prod(np.linalg.svd(x, compute_uv=False)**2,axis=-1)
def raw(n,k,l,C,noise,p,q,t,m,seed):
    d=n*(k+l)
    z=ndtri(qmc.Sobol(d,scramble=True,seed=seed).random_base2(m)).reshape(-1,n,k+l)
    A=z[:,:,:k].copy(); A[:,0,0]+=t
    B=A@C+z[:,:,k:]@noise.T
    return np.mean(gram_det(A)**p*gram_det(B)**q)

def reduced(n,k,l,C,noise,p,q,t,m,seed):
    d=n+(k-1)+(k-1)*k//2+n*l
    uu=qmc.Sobol(d,scramble=True,seed=seed).random_base2(m)
    z=ndtri(uu); N=len(z); idx=0
    U=z[:,:n].copy(); U[:,0]+=t; r=np.linalg.norm(U,axis=1); idx+=n
    A=np.zeros((N,n,k)); A[:,0,0]=r; A[:,0,1:]=z[:,idx:idx+k-1];idx+=k-1
    K=1.
    for i in range(k-1):
        df=n-1-i
        A[:,i+1,i+1]=np.sqrt(chi2.ppf(uu[:,idx],df+2*p));idx+=1
        K*=2**p*np.exp(gammaln(df/2+p)-gammaln(df/2))
        for j in range(i+1,k-1):
            A[:,i+1,j+1]=z[:,idx];idx+=1
    E=z[:,idx:].reshape(-1,n,l)@noise.T
    B=A@C+E
    return K*np.mean(r**(2*p)*gram_det(B)**q)

if __name__=='__main__':
    fixtures=[
       (2,2,1,np.array([[.7],[-.45]]),np.array([[.4]]),.23,.67),
       (2,2,2,np.array([[.75,.2],[-.4,.55]]),np.array([[.45,0],[.1,.6]]),.71,.38),
       (3,3,2,np.array([[.5,-.7],[.45,.1],[-.25,.3]]),np.array([[.55,0],[-.1,.7]]),.37,.61)
    ]
    results=[]
    for j,(n,k,l,C,noise,p,q) in enumerate(fixtures):
        for t in [0.,.5,2.]:
            rr=np.array([raw(n,k,l,C,noise,p,q,t,17,6100+i) for i in range(4)])
            tt=np.array([reduced(n,k,l,C,noise,p,q,t,17,6200+i) for i in range(4)])
            rel=abs(rr.mean()-tt.mean())/tt.mean()
            se=np.sqrt(rr.var(ddof=1)/4+tt.var(ddof=1)/4)
            print(j,t,'raw',rr.mean(),'tilt',tt.mean(),'relative',rel,'empirical_se',se,flush=True)
            assert rel<.01 and abs(rr.mean()-tt.mean())<max(.005*tt.mean(),6*se)
            results.append([j,t,float(rr.mean()),float(tt.mean()),float(rel),float(se)])
    print('PASS paired method benchmarks',len(results),'max relative',max(x[4] for x in results))
    json.dump(results,open('markov_replay_results.json','w'),indent=2)
