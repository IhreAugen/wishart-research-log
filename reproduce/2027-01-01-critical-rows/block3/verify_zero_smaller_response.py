"""Fractional q->0 large-amplitude diagnostic and projected negative moments.
Not a sign-grid proof of the uniform small-q interval."""
from pathlib import Path
import json,math
import numpy as np
from scipy.stats import norm,qmc
rng=np.random.default_rng(20270107)
# Marginal projection model r>=2: moments approaching inverse first power,
# including s=0 and extreme s, compare log moment control.
res=[]
for N,r in [(3,2),(4,2),(4,3),(4,4)]:
 a=norm.ppf(qmc.Sobol(d=N+r,scramble=True,seed=N*20+r).random_base2(17));W=a[:,:N];W=W/np.linalg.norm(W,axis=1)[:,None];Z=a[:,N:]
 for s in [0.,1e-4,.02,.2,1.]:
  nrm=np.linalg.norm(W[:,:r]+s*Z,axis=1)
  res.append(dict(N=N,rank=r,s=s,negative_1p25=float(np.mean(nrm**-1.25)),log_abs_4=float(np.mean(abs(np.log(nrm))**4))))
# Actual derivative finite difference at tiny q, normalize C by center b^2.
def logdet(X):
 _,T=np.linalg.qr(X,mode='reduced');return 2*np.sum(np.log(np.maximum(abs(np.diagonal(T,axis1=-2,axis2=-1)),1e-300)),axis=-1)
out=[];N=3;ell=2
D=norm.ppf(qmc.Sobol(d=N*(N+ell),scramble=True,seed=20270108).random_base2(16)).reshape(-1,N,N+ell);B=D[:,:,:N];F0=D[:,:,N:]
for rho in [0.,.99999,1.]:
 C=rho*B[:,:,:ell]+math.sqrt(1-rho*rho)*F0
 for p in [.12,.8]:
  for q in [.01,1e-5,1e-8]:
   for label,a in [('unloaded',0.),('shrinking',.04*math.sqrt(q)),('finite',.7),('divergent',30.)]:
    for b in [20.,10000.]:
     def elllog(t):
      X=B.copy();Y=C.copy();X[:,0,0]+=a*t;Y[:,0,0]+=b*t
      return p*(logdet(X)-(2*np.log(a) if a>=1 else 0))+q*(logdet(Y)-2*np.log(b))
     eps=1e-4;hi=elllog(math.exp(eps));lo=elllog(math.exp(-eps));base=elllog(1.)
     score=np.mean(np.exp(lo)*np.expm1(hi-lo))/(2*eps*np.mean(np.exp(base)))
     out.append(dict(rho=rho,p=p,q=q,label=label,a=a,b=b,scaled_derivative=float(score/(q if label in ['unloaded','shrinking'] else 1))))
   vals=[z['scaled_derivative'] for z in out if z['p']==p and z['q']==q and z['rho']==rho and z['b']==10000.]
   print('rho,p,q',rho,p,q,'large b scaled derivatives',vals,flush=True)
print('projection moment diagnostics',len(res),'near-zero smaller power amplitude cases',len(out),flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(projection=res,derivative=out),indent=2)+'\n')
