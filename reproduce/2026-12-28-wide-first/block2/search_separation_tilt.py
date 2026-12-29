"""Screen determinant-tilt shape polynomial for first-wide separation.
No proof is inferred from random search.
"""
import numpy as np
from scipy.optimize import minimize
from pathlib import Path
import json
def coeffs(C,K,n):
    A=C+K;a=np.diagonal(A,axis1=-2,axis2=-1);k=np.diagonal(K,axis1=-2,axis2=-1)
    c1=0.;c2=0.;c3=np.prod(k,axis=-1)
    for i,j,l in [(0,1,2),(1,0,2),(2,0,1)]:
        delta=A[...,j,l]**2-C[...,j,l]**2
        c1+=n*n*k[...,i]*a[...,j]*a[...,l]+2*n*(k[...,i]*A[...,j,l]**2+a[...,i]*delta)
        c2+=n*a[...,i]*k[...,j]*k[...,l]+2*k[...,i]*delta
    c1+=8*(A[...,0,1]*A[...,0,2]*A[...,1,2]-C[...,0,1]*C[...,0,2]*C[...,1,2])
    return c1,c2,c3
rng=np.random.default_rng(281227)
mins=[1e9,1e9,1e9];best=[None]*3
for i in range(40):
    N=4000
    B=rng.normal(size=(N,3,3))
    if i%3==0:B[:,:,1:]*=.001
    C=B@np.swapaxes(B,-1,-2)
    L=rng.normal(size=(N,2,3))*10**rng.uniform(-2,2,size=(N,1,1))
    if i%4==0:L[:,1:]*=.001
    K=np.swapaxes(L,-1,-2)@L
    dg=np.sqrt(np.diagonal(C+K,axis1=-1,axis2=-2));C=C/dg[:,:,None]/dg[:,None,:];K=K/dg[:,:,None]/dg[:,None,:]
    v=coeffs(C,K,2)
    delta=10**rng.uniform(-2,2,size=N)
    # scale by total diagonal loading to avoid artificial tiny case
    t=np.trace(K,axis1=-2,axis2=-1)
    vals=[v[0]/t,v[1]/(t*t),(v[0]+delta*v[1]+delta**2*v[2])/t]
    for j,a in enumerate(vals):
        k=int(np.argmin(a))
        if a[k]<mins[j]:
            mins[j]=float(a[k]);best[j]=dict(C=C[k].tolist(),K=K[k].tolist(),delta=float(delta[k]),coeffs=[float(b[k]) for b in v])
print(mins,best)
Path(__file__).with_name('search_separation_tilt.json').write_text(json.dumps(dict(mins=mins,best=best),indent=2)+'\n')
