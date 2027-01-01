"""Does separating the simplex-weight monomials retain PSD? Targeted
sufficient-condition probe to reduce exact l=3 Schur certification.
"""
import numpy as np
from itertools import product
from adjacent_l3_poisson_probe import MM,coeffs,Fcoef,zpoly
def one(q,a,n):
 M=MM(q);z=coeffs(4,q,n);W=Fcoef(a,range(3))
 fs=np.array([Fcoef(a,[j for j in range(3) if j!=i]) for i in range(3)])
 zfs=np.array([zpoly(f) for f in fs]);Ls=fs+zfs
 m=M@W;mk=Ls@M.T
 v1=z[2]*m+z[3]*mk;v2=z[3]*m+z[4]*mk
 g=fs@v1.T;h=zfs@v1.T;c=Ls@v2.T;k0=z[1]*W@m+z[2]*(mk@W)
 D={}
 for i,j in [(0,1),(0,2),(1,2)]:
  f=Fcoef(a,[k for k in range(3) if k not in (i,j)])
  dz=zpoly(f+zpoly(f));D[i,j]=v2@dz
 groups={}
 for i,j,k in product(range(3),repeat=3):
  key=tuple(sorted([i,j,k]));A=groups.setdefault(key,np.zeros((4,4)))
  A[i,i]+=a[i]*(g[i,k]+c[j,k])
  A[i,3]+=a[i]*h[i,k];A[3,i]+=a[i]*h[i,k];A[3,3]+=g[i,k]+k0[k]
  if i!=j:
   ij=tuple(sorted([i,j]))
   d=D[ij][k]*.5
   A[i,i]-=d*a[i]**2;A[j,j]-=d*a[j]**2
   A[i,j]+=d*a[i]*a[j];A[j,i]+=d*a[i]*a[j]
 for key,A in groups.items():
  ev=np.linalg.eigvalsh(A).min();norm=max(np.max(abs(A)),1.e-100)
  if ev<-1.e-8*norm:return ev/norm,key,A
 return 0,None,None
rng=np.random.default_rng(20270101)
for q in [.1,.5,1.,2,4,8,20,100]:
 mn=0;f=None
 for i in range(300):
  a=rng.choice([.05,.3,.8,1.],3)
  n=int(rng.choice([1,2,3,4,7,10,20,100]))
  x,k,A=one(q,a,n)
  if x<mn:mn=x;f=dict(a=a.tolist(),n=n,key=k,A=A.tolist())
 print(q,mn,f,flush=True)
