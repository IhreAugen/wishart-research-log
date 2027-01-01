"""Finite float reconnaissance of actual first integrated separation (2,2,1), N=2.
No conditional-monotonicity proxy. Any negative sign needs exact replay.
"""
import numpy as np, math, json
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
from scipy.optimize import minimize

def raw(C,p,q,h):
 z=(0,)*5
 @lru_cache(None)
 def moment(count):
  if not any(count):return 1.
  s=sum(count)
  if s%2:return 0.
  i=next(k for k in range(5) if count[k]);r=list(count);r[i]-=1
  val=0.
  for j,n in enumerate(r):
   if n and C[i,j]:
    v=r.copy();v[j]-=1
    val+=n*C[i,j]*moment(tuple(v))
  return val
 def f(p,q,h):
  ans=0.
  for i in range(2*p+1):
   for j in range(2*q+1):
    c=(-1)**(i+j)*math.comb(2*p,i)*math.comb(2*q,j)
    for k in range(h+1):
     x=(2*p-i,i,2*q-j,j,2*k);y=(i,2*p-i,j,2*q-j,2*(h-k))
     ans+=c*math.comb(h,k)*moment(x)*moment(y)
  return ans
 x=f(p,q,h);u=f(p,0,0);v=f(0,q,h)
 return x/(u*v)
def Cparam(r,z):
 R=np.diag(r)
 A=np.block([[np.eye(2),R],[R,np.eye(2)]])
 # Explicit independent canonical mode factor C=LL^T with z scalar load
 L=np.block([[np.eye(2),np.zeros((2,2))],[R,np.diag(np.sqrt(1-r*r))]])
 c=L@z
 return np.block([[A,c[:,None]],[c[None,:],np.ones((1,1))]])
def main():
 rng=np.random.default_rng(20261231)
 results=[];negative=[]
 for p,q,h in [(2,2,1),(2,2,2),(2,2,4),(2,2,8),(2,3,2),(3,3,2)]:
  best=(float('inf'),None)
  for i in range(1600):
   # Mix ordinary random parameters and near singular canonical modes.
   r=rng.uniform(0,1,2) if i%3 else np.power(10.,rng.uniform(-4,0,2))
   if i%4==0:r=1-np.power(10.,rng.uniform(-4,0,2))
   z=rng.normal(size=4);z/=np.linalg.norm(z)
   norm= rng.uniform(0,1) if i%2 else 1-10**rng.uniform(-4,0)
   z*=norm
   if i%5==0: # A uncorrelated with scalar; norm in B innovation only
    z[:2]=0;z*=norm/max(np.linalg.norm(z),1e-9)
   C=Cparam(r,z)
   rat=raw(C,p,q,h)
   if rat<best[0]:best=(rat,[r.tolist(),z.tolist()])
   if rat<1-1e-7:negative.append([p,q,h,rat,C.tolist()])
  results.append(dict(p=p,q=q,h=h,minimum=best[0],r_z=best[1]))
  print(results[-1],flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(fixtures=9600,results=results,negative=negative[:50]),indent=2)+'\n')
if __name__=='__main__':main()
