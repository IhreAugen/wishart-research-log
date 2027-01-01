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
from flint import fmpq_mpoly_ctx,fmpq
ctx=fmpq_mpoly_ctx.get(('a0','a1','a2','a3','Q'))
a0,a1,a2,a3,Q=ctx.gens();R=ctx.constant
a=[a0,a1,a2,a3];q=1+3*Q if fixed is None else R(fmpq(fixed.numerator,fixed.denominator))
C=lambda x,y=1:fmpq(x,y)
# M from the exact noncentral-Gaussian determinant-square method.
import sympy as sp,ast
data=json.loads(Path("central_squared_l4.json").read_text())
M=[[R(0) for j in range(5)]for i in range(5)]
Qsym=sp.symbols('q')
for key,val in data['central_poly_basis'].items():
 i,j=ast.literal_eval(key);P=sp.Poly(sp.sympify(val),Qsym)
 entry=sum(R(fmpq(int(c.p),int(c.q)))*q**k[0] for k,c in P.terms())/(1 if i==j else 2)
 M[i][j]=M[j][i]=entry
dot=lambda A,B:sum(x*y for x,y in zip(A,B))
mv=lambda A:[dot(row,A) for row in M]
def fv(inds):
 f=[R(1)]+[R(0)]*4
 for j in inds:
  f=[f[0]]+[f[i]+a[j]*f[i-1] for i in range(1,5)]
 return f
def zv(f):return [R(0)]+f[:-1]
def add(A,B):return [x+y for x,y in zip(A,B)]
W=fv(range(4));fs=[fv([j for j in range(4) if j!=i]) for i in range(4)]
zfs=[zv(f) for f in fs];Ls=[add(f,zv(f)) for f in fs];m=mv(W);ls=[mv(l) for l in Ls]
def matrix(kind,key):
 v1=[m]*4 if kind==2 else ls
 v2=[[R(0)]*5]*4 if kind==2 else [m]*4
 g=[[dot(f,v) for v in v1] for f in fs];h=[[dot(f,v) for v in v1] for f in zfs]
 c=[[dot(f,v) for v in v2] for f in Ls]
 k0=[dot(W,v) for v in ls] if kind==2 else [R(0)]*4
 D={}
 for i,j in __import__("itertools").combinations(range(4),2):
  f=fv([k for k in range(4) if k not in (i,j)]);dz=zv(add(f,zv(f)));D[i,j]=[dot(dz,v) for v in v2]
 G=[[R(0) for _ in range(5)]for _ in range(5)]
 for i,j,k in sorted(set(permutations(key))):
  G[i][i]+=a[i]*(g[i][k]+c[j][k])
  G[i][4]+=a[i]*h[i][k];G[4][i]+=a[i]*h[i][k];G[4][4]+=g[i][k]+k0[k]
  if i!=j:
   d=D[tuple(sorted([i,j]))][k]*C(1,2)
   G[i][i]-=d*a[i]**2;G[j][j]-=d*a[j]**2
   G[i][j]+=d*a[i]*a[j];G[j][i]+=d*a[i]*a[j]
 idx=sorted(set(key));idx=[4]+idx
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
 for j,dg in enumerate(deg):
  L=lcm(*(comb(dg,k) for k in range(dg+1)))
  pp=np.moveaxis(p,j,0)
  for i in range(dg,-1,-1):
   pp[i]=sum(pp[k]*(comb(i,k)*(L//comb(dg,k))) for k in range(i+1))
  den*=L
 # Preserve original rational extrema (conversion itself used integer-only arithmetic).
 return p,deg,den
out=[]
for kind in [2,3]:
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
   assert neg==0 and max(B.ravel())>0,(kind,key,n,mn)
Path('l4_simplex_exact_fast_'+(str(fixed).replace('/','_') if fixed else '1to4')+'.json').write_text(json.dumps(out,indent=2)+'\n')
