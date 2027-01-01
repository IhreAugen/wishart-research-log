"""Exact sufficient-condition attempt for (1,4,3), wider power 2.
Prove each cubic simplex weight coefficient matrix is PSD separately.
This is stronger than the desired Schur positivity.
"""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from fractions import Fraction as F
from itertools import product,permutations
from math import comb
import numpy as np
import sys,time,json
from pathlib import Path
fixed=None if len(sys.argv)<2 else F(sys.argv[1])
R,a0,a1,Q=ring('a0,a1,Q',QQ)
a=[a0,a1];q=1+3*Q if fixed is None else R(QQ(fixed.numerator,fixed.denominator))
C=lambda x,y=1:R.domain.convert(F(x,y))
M=[[R(1),q*C(2,3),q*(14*q+11)*C(1,15)],
 [q*C(2,3),4*q*(q-1)*C(1,15),2*q*(q-1)*(2*q+1)*C(1,15)],
 [q*(14*q+11)*C(1,15),2*q*(q-1)*(2*q+1)*C(1,15),q*(q-1)*(4*q*q-1)*C(1,30)]]
dot=lambda A,B:sum(x*y for x,y in zip(A,B))
mv=lambda A:[dot(row,A) for row in M]
def fv(inds):
 f=[R(1),R(0),R(0)]
 for j in inds:
  f=[f[0]]+[f[i]+a[j]*f[i-1] for i in range(1,3)]
 return f
def zv(f):return [R(0)]+f[:-1]
def add(A,B):return [x+y for x,y in zip(A,B)]
W=fv(range(2));fs=[fv([j for j in range(2) if j!=i]) for i in range(2)]
zfs=[zv(f) for f in fs];Ls=[add(f,zv(f)) for f in fs];m=mv(W);ls=[mv(l) for l in Ls]
def matrix(kind,key):
 v1=[m]*2 if kind==2 else ls
 v2=[[R(0)]*3]*2 if kind==2 else [m]*2
 g=[[dot(f,v) for v in v1] for f in fs];h=[[dot(f,v) for v in v1] for f in zfs]
 c=[[dot(f,v) for v in v2] for f in Ls]
 k0=[dot(W,v) for v in ls] if kind==2 else [R(0)]*2
 D={}
 for i,j in [(0,1)]:
  f=fv([k for k in range(2) if k not in (i,j)]);dz=zv(add(f,zv(f)));D[i,j]=[dot(dz,v) for v in v2]
 G=[[R(0) for _ in range(3)]for _ in range(3)]
 for i,j,k in sorted(set(permutations(key))):
  G[i][i]+=a[i]*(g[i][k]+c[j][k])
  G[i][2]+=a[i]*h[i][k];G[2][i]+=a[i]*h[i][k];G[2][2]+=g[i][k]+k0[k]
  if i!=j:
   d=D[tuple(sorted([i,j]))][k]*C(1,2)
   G[i][i]-=d*a[i]**2;G[j][j]-=d*a[j]**2
   G[i][j]+=d*a[i]*a[j];G[j][i]+=d*a[i]*a[j]
 idx=sorted(set(key));idx=[2]+idx
 return [[G[i][j] for j in idx] for i in idx],idx
def det(A):
 n=len(A);s=R(0)
 for perm in permutations(range(n)):
  c=(-1)**sum(perm[i]>perm[j] for i in range(n) for j in range(i+1,n))
  v=R(c)
  for i,j in enumerate(perm):v*=A[i][j]
  s+=v
 return s
def bernstein(P):
 deg=P.degrees();p=np.full(tuple(i+1 for i in deg),F(0),dtype=object)
 for ii,co in P.items():p[ii]=F(int(co.numerator),int(co.denominator))
 for j,dg in enumerate(deg):
  pp=np.moveaxis(p,j,0)
  for i in range(dg,-1,-1):pp[i]=sum(pp[k]*F(comb(i,k),comb(dg,k)) for k in range(i+1))
 return p,deg
out=[]
for kind in [2,3]:
 for key in [(0,0,0),(0,0,1)]:
  G,idx=matrix(kind,key)
  for n in range(1,len(idx)+1):
   st=time.monotonic();P=det([row[:n] for row in G[:n]])
   # Strip explicit powers a0,a1,a2 or Q (positive on interior) and
   # test primitive coefficient polynomial.
   mins=[min(k[i] for k in P) for i in range(3)]
   P=R.from_dict({tuple(k[i]-mins[i] for i in range(3)):v for k,v in P.items()})
   B,deg=bernstein(P);mn=min(B.ravel());neg=sum(x<0 for x in B.ravel())
   row=dict(kind=kind,key=key,minor=n,degree=list(deg),negative=neg,min=str(mn),max=str(max(B.ravel())),count=B.size,seconds=round(time.monotonic()-st,3),monomial=mins)
   out.append(row);print(row,flush=True)
   assert neg==0 and max(B.ravel())>0,(kind,key,n,mn)
Path('l2_simplex_exact_'+(str(fixed).replace('/','_') if fixed else '1to4')+'.json').write_text(json.dumps(out,indent=2)+'\n')
