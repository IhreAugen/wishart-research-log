"""Search exact local response obstruction for (1,2,1,1), two real rows.
Direct raw Gaussian moment Hessian along the first row. No sign inference
without rational exact replay. All sampled covariances strictly SPD."""
import numpy as np
from itertools import combinations
from math import comb
from functools import lru_cache
from pathlib import Path
import json

def hessian(C,p,h,k):
 @lru_cache(None)
 def m(a):
  if not any(a):return 1.
  i=next(j for j,x in enumerate(a) if x)
  r=list(a);r[i]-=1
  val=0.
  for j,n in enumerate(r):
   if n:
    q=r[:];q[j]-=1
    val+=n*C[i,j]*m(tuple(q))
  return val
 H=np.zeros((4,4));base=0.
 for i in range(2*p+1):
  for j in range(h+1):
   for l in range(k+1):
    a=(2*p-i,i,2*j,2*l);b=(i,2*p-i,2*(h-j),2*(k-l))
    co=(-1)**i*comb(2*p,i)*comb(h,j)*comb(k,l)*m(b)
    base+=co*m(a)
    for r in range(4):
     if a[r]>=2:
      t=list(a);t[r]-=2;H[r,r]+=co*comb(a[r],2)*m(tuple(t))
     for s in range(r+1,4):
      if a[r] and a[s]:
       t=list(a);t[r]-=1;t[s]-=1
       v=co*a[r]*a[s]*m(tuple(t))/2
       H[r,s]+=v;H[s,r]+=v
 return H/base
def scan():
 rng=np.random.default_rng(12231);rec=[];bad=[]
 for p,h,k in [(1,1,1),(1,1,2),(2,1,1),(1,2,2),(2,2,2),(3,1,2),(4,2,3)]:
  best=(1,None,None)
  for i in range(2800):
   r=rng.integers(1,5);L=rng.normal(size=(r,4));C=L.T@L+np.eye(4)*10**rng.uniform(-5,1)
   # standardize / whiten wide B block, scalar individual variances, improving numerical conditioning
   V=np.linalg.cholesky(C[:2,:2]);T=np.eye(4);T[:2,:2]=np.linalg.inv(V)
   T[2,2]=1/np.sqrt(C[2,2]);T[3,3]=1/np.sqrt(C[3,3]);C=T@C@T.T
   H=hessian(C,p,h,k)
   v,U=np.linalg.eigh(H);a=float(v[0])
   if a<best[0]:best=(a,C.copy(),U[:,0].copy())
   if a < -1e-8 and len(bad)<30:
    bad.append(dict(p=p,h=h,k=k,score=a,C=C.tolist(),v=U[:,0].tolist()))
  rec.append(dict(p=p,h=h,k=k,best=best[0],C=best[1].tolist(),v=best[2].tolist()))
  print(rec[-1]['p'],h,k,best[0],flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(records=rec,negative=bad),indent=2)+'\n')
if __name__=='__main__':scan()
