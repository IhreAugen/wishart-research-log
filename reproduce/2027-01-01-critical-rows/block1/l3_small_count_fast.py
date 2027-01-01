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
fixed=int(sys.argv[1]) if len(sys.argv)>1 else 1
from flint import fmpq_mpoly_ctx,fmpq
ctx=fmpq_mpoly_ctx.get(('a0','a1','a2','Q','t'))
a0,a1,a2,Q,t=ctx.gens();R=ctx.constant
a=[a0,a1,a2];q=Q
C=lambda x,y=1:fmpq(x,y)
# M from central_squared_general, symmetric basis offdiagonals halved.
M=[[R(1),q*C(1,2),q*(8*q+7)*C(1,18),q*(2*q+1)*(2*q+3)*C(1,6)],
   [q*C(1,2),q*(q-1)*C(1,6),q*(q-1)*(2*q+1)*C(1,18),q*(q-1)*(2*q+1)*(7*q+9)*C(1,90)],
   [q*(8*q+7)*C(1,18),q*(q-1)*(2*q+1)*C(1,18),q*(q-1)*(2*q-1)*(2*q+1)*C(1,90),q*(q-1)*(q+1)*(2*q-1)*(2*q+1)*C(1,90)],
   [q*(2*q+1)*(2*q+3)*C(1,6),q*(q-1)*(2*q+1)*(7*q+9)*C(1,90),q*(q-1)*(q+1)*(2*q-1)*(2*q+1)*C(1,90),q*q*(q-1)*(q+1)*(2*q-1)*(2*q+1)*C(1,180)]]
dot=lambda A,B:sum(x*y for x,y in zip(A,B))
mv=lambda A:[dot(row,A) for row in M]
def fv(inds):
 f=[R(1),R(0),R(0),R(0)]
 for j in inds:
  f=[f[0]]+[f[i]+a[j]*f[i-1] for i in range(1,4)]
 return f
def zv(f):return [R(0)]+f[:-1]
def add(A,B):return [x+y for x,y in zip(A,B)]
W=fv(range(3));fs=[fv([j for j in range(3) if j!=i]) for i in range(3)]
zfs=[zv(f) for f in fs];Ls=[add(f,zv(f)) for f in fs];m=mv(W);ls=[mv(l) for l in Ls]
def coeffs(n0):
 n=R(n0) if n0<4 else R(4)+t
 h=q;gamma=q-2
 from functools import reduce
 def prod(A):
  r=R(1)
  for x in A:r*=x
  return r
 D=prod(h+1+j for j in range(3))
 T=[h*D]+[prod(n-k for k in range(i))*prod(h+1+k for k in range(i-1,3)) for i in range(1,5)]
 return [R(0)]+[(gamma+j)*T[j]+j*T[j-1] for j in range(1,5)]
z=coeffs(fixed)
def matrix(kind,key):
 v1=[[z[2]*x+z[3]*y for x,y in zip(m,li)] for li in ls]
 v2=[[z[3]*x+z[4]*y for x,y in zip(m,li)] for li in ls]
 g=[[dot(f,v) for v in v1] for f in fs];h=[[dot(f,v) for v in v1] for f in zfs]
 c=[[dot(f,v) for v in v2] for f in Ls]
 k0=[z[1]*dot(W,m)+z[2]*dot(W,v) for v in ls]
 D={}
 for i,j in [(0,1),(0,2),(1,2)]:
  f=fv([k for k in range(3) if k not in (i,j)]);dz=zv(add(f,zv(f)));D[i,j]=[dot(dz,v) for v in v2]
 G=[[R(0) for _ in range(4)]for _ in range(4)]
 for i,j,k in sorted(set(permutations(key))):
  G[i][i]+=a[i]*(g[i][k]+c[j][k])
  G[i][3]+=a[i]*h[i][k];G[3][i]+=a[i]*h[i][k];G[3][3]+=g[i][k]+k0[k]
  if i!=j:
   d=D[tuple(sorted([i,j]))][k]*C(1,2)
   G[i][i]-=d*a[i]**2;G[j][j]-=d*a[j]**2
   G[i][j]+=d*a[i]*a[j];G[j][i]+=d*a[i]*a[j]
 idx=sorted(set(key));idx=[3]+idx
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
 from math import lcm
 deg=P.degrees();p=np.full(tuple(i+1 for i in deg),0,dtype=object)
 co=P.to_dict();den=lcm(*(int(v.denominator) for v in co.values()))
 for ix,v in co.items():p[ix]=int(v.numerator)*(den//int(v.denominator))
 for j,dg in enumerate(deg[:4]):
  L=lcm(*(comb(dg,k) for k in range(dg+1)))
  pp=np.moveaxis(p,j,0)
  for i in range(dg,-1,-1):
   pp[i]=sum(pp[k]*(comb(i,k)*(L//comb(dg,k))) for k in range(i+1))
  den*=L
 # Preserve original rational extrema (conversion itself used integer-only arithmetic).
 return p,deg,den
out=[]
for kind in [1]:
 for key in [(0,0,0),(0,0,1),(0,1,2)]:
  G,idx=matrix(kind,key)
  for n in range(1,len(idx)+1):
   st=time.monotonic();P=det([row[:n] for row in G[:n]])
   # Strip explicit powers a0,a1,a2 or Q (positive on interior) and
   # test primitive coefficient polynomial.
   mins=[min(k[i] for k in P.to_dict()) for i in range(5)]
   P=ctx.from_dict({tuple(k[i]-mins[i] for i in range(5)):v for k,v in P.to_dict().items()})
   B,deg,den=bernstein(P);mn=F(min(B.ravel()),den);neg=sum(x<0 for x in B.ravel())
   row=dict(kind=kind,key=key,minor=n,degree=list(map(int,deg)),negative=neg,min=str(mn),max=str(F(max(B.ravel()),den)),count=B.size,seconds=round(time.monotonic()-st,3),monomial=list(map(int,mins)))
   out.append(row);print(row,flush=True)
   assert neg==0 and max(B.ravel())>0,(fixed,key,n,mn)
for i,j in [(0,0),(0,1)]:
 P=z[2]*dot(W,m)+z[3]*(dot(W,ls[i])+dot(W,ls[j]))+z[4]*dot(Ls[i],ls[j])
 B,deg,den=bernstein(P);row=dict(quad=[i,j],degree=list(map(int,deg)),negative=sum(x<0 for x in B.ravel()),min=str(F(min(B.ravel()),den)),max=str(F(max(B.ravel()),den)),count=B.size);out.append(row);print(row,flush=True);assert row['negative']==0 and max(B.ravel())>0
Path('l3_small_count_fast_'+str(fixed)+'.json').write_text(json.dumps(out,indent=2)+'\n')
