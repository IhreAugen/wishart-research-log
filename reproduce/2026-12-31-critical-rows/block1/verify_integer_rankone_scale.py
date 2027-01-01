"""Exact independent raw conditional noncentral Wishart polynomial vs the
rank-one scale decomposition. General analytic q,h integer result not a grid.
"""
from fractions import Fraction as F
from itertools import permutations,combinations
from collections import defaultdict
from functools import lru_cache
from math import factorial,comb,prod
from pathlib import Path
import json,random

def add(P,Q):
 R=list(P)+[F(0)]*max(0,len(Q)-len(P))
 for i,v in enumerate(Q):R[i]+=v
 return R
def mul(P,Q):
 R=[F(0)]*(len(P)+len(Q)-1)
 for i,v in enumerate(P):
  for j,w in enumerate(Q):R[i+j]+=v*w
 return R
def scale(P,c):return [c*v for v in P]
def power(P,q):
 R=[F(1)]
 for _ in range(q):R=mul(R,P)
 return R
def pad(P,n):return P+[F(0)]*(n-len(P))
def rising(a,n):return prod(a+i for i in range(n))
def hcoef(q,h,a,j):return F(comb(q,j)*comb(h,j)*factorial(j))/rising(a,j)
def formula(n,q,h,A,B,Q):
 R=[F(0)]
 for j in range(min(q,h)+1):
  P=mul(mul(power([1,A],q-j),power([1,B],h-j)),power(Q,j))
  R=add(R,scale(P,hcoef(q,h,F(n,2),j)))
 return R
def decomp(n,q,h,c,u,b):
 lam=sum(x*x for x in c); A=sum(x*x for x in u);B=b*b;al=sum(x*y for x,y in zip(c,u))
 ell=lam-al*al/A if A else lam
 Q=[lam,A*lam-al*al+2*b*al,A*B]
 P0=[al*al/A if A else 0,2*b*al,A*B]
 S=[F(0)]
 for l in range(min(q,h)+1):
  T=formula(n+2*l,q-l,h-l,A,B,P0)
  assert all(x>=0 for x in T)
  S=add(S,scale(mul(power([1,A],l),T),hcoef(q,h,F(n,2),l)*ell**l))
 D=formula(n,q,h,A,B,Q)
 assert S==D
 assert all(x>=0 for x in S)
 return S
def sgn(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def dictmul(P,Q):
 R=defaultdict(int)
 for a,c in P.items():
  for b,d in Q.items():
   R[tuple(tuple(sorted(x+y)) for x,y in zip(a,b))]+=c*d
 return {k:v for k,v in R.items() if v}
def dictpower(P,q,one):
 R=one
 for _ in range(q):R=dictmul(R,P)
 return R
def dictadd(P,Q):
 R=defaultdict(int,P)
 for k,v in Q.items():R[k]+=v
 return {k:v for k,v in R.items() if v}
def polyraw(n,k,q,h,c,u,b):
 one={tuple(() for _ in range(n)):1}
 def var(row,col):return tuple((col,) if i==row else () for i in range(n))
 wide={}
 for ix in combinations(range(n),k):
  D={}
  for p in permutations(range(k)):
   term=tuple((p[ix.index(i)],) if i in ix else () for i in range(n))
   D[term]=sgn(p)
  wide=dictadd(wide,dictpower(D,2,one))
 S=dictadd({}, {tuple((k,k) if i==j else () for i in range(n)):1 for j in range(n)})
 H=dictmul(dictpower(wide,q,one),dictpower(S,h,one))
 V=[[F(int(i==j)) for i in range(k+1)] for j in range(k+1)]
 for j,v in enumerate(c):V[j][k]=V[k][j]=v
 def moments(meanload):
  @lru_cache(None)
  def f(t):
   if not t:return [F(1)]
   i=t[0]
   # Polynomial in physical first-row mean parameter r.
   out=[F(0)]
   if meanload[i]:out=add(out,[F(0)]+scale(f(t[1:]),meanload[i]))
   for j,x in enumerate(t[1:],1):
    if V[i][x]:out=add(out,scale(f(t[1:j]+t[j+1:]),V[i][x]))
   return out
  return f
 fs=[moments(u+[b])]+[moments([0]*(k+1))]*(n-1)
 out=[F(0)]
 for terms,co in H.items():
  P=[F(co)]
  for f,t in zip(fs,terms):P=mul(P,f(t))
  out=add(out,P)
 assert all(v==0 for v in out[1::2])
 return out[::2]
def main():
 r=random.Random(20261231);records=[]
 for n,k,q,h in [(2,2,1,2),(2,2,2,2),(2,2,3,1),(3,2,2,3),(3,3,2,1),(3,3,1,2),(4,2,2,2)]:
  for _ in range(3):
   c=[F(r.randint(-3,3),10) for j in range(k)]
   u=[F(r.randint(-3,3),2) for j in range(k)];b=F(r.randint(-3,3),2)
   if not any(u+[b]):b=1
   Q=decomp(n,q,h,c,u,b)
   raw=polyraw(n,k,q,h,c,u,b)
   K=prod(prod(n-i+2*j for j in range(q)) for i in range(k))*prod(n+2*j for j in range(h))
   fromraw=[v*prod(n+2*i for i in range(j))/K for j,v in enumerate(raw)]
   m=max(len(Q),len(fromraw))
   assert pad(Q,m)==pad(fromraw,m),(Q,fromraw)
   assert all(v>=0 for v in raw)
   assert Q[1]>0
   records.append(dict(n=n,k=k,q=q,h=h,c=list(map(str,c)),u=list(map(str,u)),b=str(b),conditional_coefficients=list(map(str,raw))))
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(replays=records),indent=2)+'\n')
 print(len(records),'full scalar-first raw conditional polynomial replays')
if __name__=='__main__':main()
