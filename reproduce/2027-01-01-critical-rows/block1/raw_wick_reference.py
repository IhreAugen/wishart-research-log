"""Exact raw Gaussian checks for target-scale failures / inequalities.
Uses polynomial means in one row and covariance perturbation Wick coefficients.
The analytic proofs in the companion note cover all real exponents.
"""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from itertools import permutations,combinations
from math import comb,factorial,prod
from pathlib import Path
import json,random
import sympy as sp
import mpmath as mp

def sign(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def mul(P,Q):
 R=defaultdict(int)
 for a,c in P.items():
  for b,d in Q.items():R[tuple(tuple(sorted(x+y)) for x,y in zip(a,b))]+=c*d
 return {k:v for k,v in R.items() if v}
def plus(*Ps):
 R=defaultdict(int)
 for P in Ps:
  for a,c in P.items():R[a]+=c
 return {k:v for k,v in R.items() if v}
def power(P,p,n):
 R={tuple(() for _ in range(n)):1}
 for _ in range(p):R=mul(R,P)
 return R
def determinant(n,cols):
 Ps=[]
 for ix in combinations(range(n),len(cols)):
  D={}
  for p in permutations(range(len(cols))):
   key=tuple((cols[p[ix.index(i)]],) if i in ix else () for i in range(n))
   D[key]=sign(p)
  Ps.append(power(D,2,n))
 return plus(*Ps)
def norm2(n,col):
 return {tuple((col,col) if i==r else () for i in range(n)):1 for r in range(n)}
def addp(P,Q):
 R=P[:]+[F(0)]*max(0,len(Q)-len(P))
 for i,v in enumerate(Q):R[i]+=v
 return R
def scp(P,c):return[c*v for v in P]
def row_mom(C,v):
 @lru_cache(None)
 def f(t):
  if not t:return [F(1)]
  i=t[0];R=[0]+scp(f(t[1:]),v[i])
  for j,b in enumerate(t[1:],1):
   if C[i][b]:R=addp(R,scp(f(t[1:j]+t[j+1:]),C[i][b]))
  return R
 return f
def conditional(P,C,v,n,full=False):
 # Need full polynomial only for small examples; else retain degree≤2.
 f=row_mom(C,v);m=row_mom(C,[0]*len(v))
 R=[F(0)]
 for key,co in P.items():
  Q=f(key[0])
  if not full:Q=Q[:3]
  c=co*prod(m(kk)[0] for kk in key[1:])
  R=addp(R,scp(Q,c))
 assert R[1]==0
 return R[::2]

