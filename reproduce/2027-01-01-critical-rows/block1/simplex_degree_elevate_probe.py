"""Discovery only: degree-elevation control for high-q simplex coefficients."""
import numpy as np
from itertools import product
from math import prod
from simplex_coeff_matrices import one
rng=np.random.default_rng(20270101)
def check(G,d):
 ks=list(G);mult=[np.bincount(k,minlength=3) for k in ks]
 # coefficient after elevation divided by multinomial(d,t)
 R=np.array([G[k] for k in ks]);mn=0;where=None
 for i in range(d+1):
  for j in range(d-i+1):
   t=(i,j,d-i-j)
   factors=np.array([prod(prod(t[l]-s for s in range(int(k[l]))) for l in range(3)) for k in mult],dtype=float)/(d*(d-1)*(d-2))
   A=np.einsum('i,ijk->jk',factors,R)
   ev=np.linalg.eigvalsh(A).min()/max(np.max(abs(A)),1e-99)
   if ev<mn:mn=ev;where=t
 return mn,where
for q in [8,20,100,1000]:
 for d in [4,6,8,12,20]:
  mn=0;f=None
  for i in range(30):
   a=rng.choice([.05,.3,.8,1.],3);n=int(rng.choice([10,30,100,300,1000]))
   G=one(q,a,n);val,key=check(G,d)
   if val<mn:mn=val;f=dict(a=a.tolist(),n=n,idx=key)
  print(q,d,mn,f,flush=True)
