"""Descriptive independent equal-norm normalized-exponent-swap check.
Uses direct Gaussian matrix determinants, no central moment formula.
"""
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri,gammaln
import json
from pathlib import Path
def K(k,p):
 return np.exp(k*p*np.log(2)+sum(gammaln((3-i)/2+p)-gammaln((3-i)/2) for i in range(k)))
def trial(p,q,rho,u,v,x,seed,power=18):
 z=ndtri(qmc.Sobol(15,scramble=True,seed=seed).random_base2(power)).reshape(-1,3,5)
 scale=1.5
 loglr=7.5*np.log(scale)-.5*(scale-1)*np.sum(z*z,axis=(1,2));z=z*np.sqrt(scale)
 B=z[:,:,:3].copy();C=B[:,:,:2]*rho+z[:,:,3:]*np.sqrt(1-rho*rho)
 B[:,0,:]+=np.sqrt(x)*u;C[:,0,:]+=np.sqrt(x)*v
 DB=np.linalg.det(B)**2;DC=np.sum(np.cross(C[:,:,0],C[:,:,1])**2,axis=1)
 a=np.mean(np.exp(loglr)*DB**p*DC**q)/(K(3,p)*K(2,q))
 b=np.mean(np.exp(loglr)*DB**q*DC**p)/(K(3,q)*K(2,p))
 return a,b
rng=np.random.default_rng(20270101);out=[]
for i,(p,q) in enumerate([(.3,1.7),(.1,.5),(.75,2.1),(.2,3.1),(1.3,2.5),(1.,.3),(.5,1.5),(2.,3.)]):
 u=rng.normal(size=3);u/=np.linalg.norm(u);v=rng.normal(size=2);v/=np.linalg.norm(v)
 rho=rng.choice([.1,.4,.85,.95],2);x=float(rng.choice([.5,2,6]))
 vals=np.array([trial(p,q,rho,u,v,x,700000+10*i+j) for j in range(6)])
 A=vals.mean(axis=0);D=vals[:,0]-vals[:,1];se=D.std(ddof=1)/np.sqrt(len(D));rel=(A[0]-A[1])/np.mean(A)
 rec=dict(p=p,q=q,rho=rho.tolist(),u=u.tolist(),v=v.tolist(),x=x,means=A.tolist(),paired_se=float(se),relative_difference=float(rel),replicates=vals.tolist());out.append(rec)
 print(i,p,q,A,rel,se,flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print("max descriptive relative mismatch",max(abs(f['relative_difference']) for f in out))
