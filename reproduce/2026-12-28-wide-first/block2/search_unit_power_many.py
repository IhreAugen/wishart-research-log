"""Small bounded numerical screen using squarefree Gaussian-MGF coefficients.
This investigates, not proves, potential minimal-row thresholds for >=4 target scalars.
"""
import itertools as it,functools as ft,numpy as np,json
from scipy.optimize import minimize
from pathlib import Path

@ft.lru_cache(None)
def masks(q):
    return [tuple(i for i in range(q) if (m>>i)&1) for m in range(1<<q)]
@ft.lru_cache(None)
def paths(S):
    return list(it.permutations(S))

def Fgrad(C,U,n):
    q=C.shape[-1];N=1<<q;ss=masks(q);K=[None]*N;F=[None]*N;F[0]=np.ones(C.shape[:-2])
    for m in range(1,N):
        S=ss[m];r=len(S);v=0.
        for p in paths(S[1:]):
            cycle=(S[0],)+p+(S[0],)
            term=1.
            for a,b in zip(cycle[:-1],cycle[1:]):term=term*C[...,a,b]
            v=v+term
        v=v*n
        for p in paths(S):
            term=U[...,p[0],p[-1]].copy()
            for a,b in zip(p[:-1],p[1:]):term*=C[...,a,b]
            v+=term
        K[m]=2**(r-1)*v
        val=0.;tt=m
        while tt:
            if tt&(m&-m):val=val+K[tt]*F[m^tt]
            tt=(tt-1)&m
        F[m]=val
    D=np.zeros_like(C)
    for i in range(q):
        D[...,i,i]=F[(N-1)^(1<<i)]
    for i in range(q):
        for j in range(i+1,q):
            m=(N-1)^(1<<i)^(1<<j);tt=m;val=0.
            while True:
                for p in paths(ss[tt]):
                    path=(i,)+p+(j,)
                    term=2**(len(p)+1)*F[m^tt].copy()
                    for a,b in zip(path[:-1],path[1:]):term*=C[...,a,b]
                    val=val+term
                if tt==0:break
                tt=(tt-1)&m
            D[...,i,j]=D[...,j,i]=val
    return F[-1],D

def correlation(B):
    B=B/np.maximum(np.linalg.norm(B,axis=-1,keepdims=True),1e-30)
    return B@np.swapaxes(B,-1,-2)
rng=np.random.default_rng(281226)
best={}
# Match the verified three-target equation first.
from search_three_gradient import grad,correlation
B=rng.normal(size=(12,3,3));C=correlation(B);M=rng.normal(size=(12,3,3));U=np.swapaxes(M,-1,-2)@M
assert np.max(np.abs(Fgrad(C,U,3)[1]-grad(C,U,3)))<1e-10
for q,n in ((4,2),(4,3),(4,4),(5,3),(5,4),(5,5)):
    records=[]
    for k in range(12):
        N=1500
        B=rng.normal(size=(N,q,q))
        if k%3==0:B[:,:,1:]*=.001
        if k%3==1:B[:,:,2:]*=.001
        C=correlation(B)
        M=rng.normal(size=(N,n,q))*10**rng.uniform(-1.5,1.1,size=(N,1,1))
        if k%4==0:M[:,1:]*=.001
        if k%4==1:M[:,2:]*=.001
        U=np.swapaxes(M,-1,-2)@M
        D=Fgrad(C,U,n)[1]
        dg=np.sqrt(np.maximum(np.diagonal(D,axis1=-2,axis2=-1),1e-30))
        metric=np.linalg.eigvalsh(D/dg[:,:,None]/dg[:,None,:])[:,0]
        ii=int(np.argmin(metric));records.append((float(metric[ii]),B[ii],M[ii]))
    rec=min(records,key=lambda x:x[0])
    def obj(v):
        B=v[:q*q].reshape(q,q);M=v[q*q:].reshape(n,q)
        C=correlation(B);U=M.T@M;D=Fgrad(C,U,n)[1]
        dg=np.sqrt(np.maximum(np.diag(D),1e-30))
        return np.linalg.eigvalsh(D/dg[:,None]/dg[None,:])[0]
    res=minimize(obj,np.r_[rec[1].ravel(),rec[2].ravel()],method='BFGS',options={'maxiter':200})
    B=res.x[:q*q].reshape(q,q);M=res.x[q*q:].reshape(n,q)
    C=correlation(B);U=M.T@M;D=Fgrad(C,U,n)[1]
    best[f"{q},{n}"]=dict(random_min=rec[0],optimized_min=float(res.fun),C=C.tolist(),U=U.tolist(),D=D.tolist())
    print(q,n,rec[0],res.fun,flush=True)
    Path(__file__).with_name('search_unit_power_many.json').write_text(json.dumps(best,indent=2)+'\n')
