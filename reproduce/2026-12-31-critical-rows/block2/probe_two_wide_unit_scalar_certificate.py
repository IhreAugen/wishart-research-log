"""Exact polynomial certificate for global wide-first separation at (2,2,1)
two real rows, unit scalar exponent. Uses only two-minor moment covariance
gradient and Schur constraint. Finite integer target powers unless analytic.
"""
from math import comb,factorial,prod
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
from collections import defaultdict
import sympy as sp,json,time
x,y=sp.symbols('x y')
def df(n):return prod(range(n,0,-2)) if n>0 else 1
@lru_cache(None)
def pmom(i,j):
 R={}
 for k in range(min(i,j)+1):
  if (i-k)%2==0 and (j-k)%2==0:
   R[k]=comb(i,k)*comb(j,k)*factorial(k)*df(i-k-1)*df(j-k-1)
 return R
def mul1(A,B):
 R=defaultdict(int)
 for a,c in A.items():
  for b,d in B.items():R[a+b]+=c*d
 return R
@lru_cache(None)
def phi(p,q):
 R=defaultdict(int)
 for i in range(2*p+1):
  for j in range(2*q+1):
   X=mul1(pmom(2*p-i,2*q-j),pmom(i,j))
   Y=mul1(pmom(i,j),pmom(2*p-i,2*q-j))
   c=(-1)**(i+j)*comb(2*p,i)*comb(2*q,j)
   for a,u in X.items():
    for b,v in Y.items():R[a,b]+=c*u*v
 M=prod(1+2*j for j in range(p))*prod(2+2*j for j in range(p))*prod(1+2*j for j in range(q))*prod(2+2*j for j in range(q))
 assert all(k[0]%2==k[1]%2==0 for k,v in R.items() if v)
 P=sp.Poly(sum(sp.Rational(v,M)*x**(a//2)*y**(b//2) for (a,b),v in R.items() if v),x,y)
 assert P.eval({x:0,y:0})==1
 return P
def bernstein(P,degree=None):
 dx,dy=P.degree_list()
 if degree:dx=max(dx,degree[0]);dy=max(dy,degree[1])
 # separable conversion, exact.
 terms=P.as_dict()
 temp={}
 for i in range(dx+1):
  for j in range(P.degree(y)+1):
   temp[i,j]=sum(c*sp.Rational(comb(i,k),comb(dx,k)) for k in range(i+1) if (k,j) in terms for c in [terms[k,j]])
 B=[]
 for i in range(dx+1):
  for j in range(dy+1):
   B.append(sum(temp.get((i,k),0)*sp.Rational(comb(j,k),comb(dy,k)) for k in range(j+1)))
 return B
def matrix(p,q):
 f=phi(p,q).as_expr();r=sp.diff(f,x);d=f-1
 K1=d+(1-x)*(p*f-x*r)
 K2=d+(1-x)*(q*d-x*r)
 cross=(1-x)*r-d
 determinant=sp.Poly(K1*K2-x*cross**2,x,y)
 return [sp.Poly(K1,x,y),sp.Poly(K2,x,y),determinant]
def main():
 out=[];bad=[]
 for p in range(1,7):
  for q in range(1,7):
   pols=matrix(p,q);cs=[]
   for pol in pols:
    B=bernstein(pol);cs.append([len(B),sum(1 for v in B if v<0),str(min(B))])
   ok=all(c[1]==0 for c in cs)
   out.append(dict(p=p,q=q,cert=ok,bernstein=cs))
   if not ok:bad.append((p,q,cs))
  print(p,'done',len(bad),flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(results=out,bad=bad),indent=2)+'\n')
 print('bad',bad[:15])
if __name__=='__main__':main()
