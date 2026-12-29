import numpy as np,json
from pathlib import Path
from scipy.optimize import differential_evolution,minimize
def grad(C,U,n=3):
    # diagonal marginal variances normalized
    mu=n+np.diagonal(U,axis1=-2,axis2=-1)
    out=np.zeros_like(U)
    for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]:
        out[...,i,i]=mu[...,j]*mu[...,k]+2*n*C[...,j,k]**2+4*C[...,j,k]*U[...,j,k]
    for i,j,k in [(0,1,2),(0,2,1),(1,2,0)]:
        out[...,i,j]=out[...,j,i]=2*C[...,i,j]*mu[...,k]+4*C[...,i,k]*C[...,j,k]
    return out
def correlation(L):
    L=L/np.maximum(np.linalg.norm(L,axis=-1,keepdims=True),1e-20)
    return L@np.swapaxes(L,-2,-1)
def run():
    rng=np.random.default_rng(281226)
    best={}
    for n in (2,3,4):
        records=[]
        for k in range(30):
            N=3000
            B=rng.normal(size=(N,3,3))
            if k%5==0:B[:,:,1:]*=0.01
            if k%5==1:B[:,:,2:]*=0.001
            C=correlation(B)
            M=rng.normal(size=(N,n,3))*10**rng.uniform(-2,2,size=(N,1,1))
            if k%3==0:M[:,1:]*=.001
            if k%3==1:M[:,2:]*=.01
            U=np.swapaxes(M,-2,-1)@M
            D=grad(C,U,n)
            # Scale by diagonal so optimization cannot find tiny artificial margins via huge nodes
            dg=np.sqrt(np.maximum(np.diagonal(D,axis1=-2,axis2=-1),1e-30))
            metric=np.linalg.eigvalsh(D/dg[:,:,None]/dg[:,None,:])[:,0]
            ii=int(np.argmin(metric))
            records.append((float(metric[ii]),B[ii],M[ii],float(np.linalg.eigvalsh(D[ii])[0])))
        rec=sorted(records,key=lambda x:x[0])[0]
        def obj(v):
            B=v[:9].reshape(3,3);M=v[9:].reshape(n,3)
            C=correlation(B);U=M.T@M
            D=grad(C,U,n);dg=np.sqrt(np.maximum(np.diag(D),1e-30))
            return np.linalg.eigvalsh(D/dg[:,None]/dg[None,:])[0]
        res=minimize(obj,np.r_[rec[1].ravel(),rec[2].ravel()],method='BFGS',options={'maxiter':400})
        B=res.x[:9].reshape(3,3);M=res.x[9:].reshape(n,3)
        C=correlation(B);U=M.T@M
        best[n]=dict(random_min=rec[0],optimized_min=float(res.fun),C=C.tolist(),U=U.tolist(),D=grad(C,U,n).tolist())
        print(n,best[n],flush=True)
    Path(__file__).with_name('search_three_gradient.json').write_text(json.dumps(best,indent=2)+'\n')

if __name__=="__main__":run()
