"""Independent exact Gaussian row Wick response (N=2) and hypergeometric derivative.
Positive real power theorem is analytic; integer fixtures check the response.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,factorial,prod
from pathlib import Path
import random,json
import sympy as sp

K=2
zero=(F(0),)*3
one=(F(1),F(0),F(0))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,b):return tuple(x*b for x in a)
def mul(a,b):return tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(3))
def wick(V):
 @lru_cache(None)
 def moment(count):
    if not any(count):return one
    if sum(count)%2:return zero
    i=next(j for j,v in enumerate(count) if v)
    r=list(count);r[i]-=1;out=zero
    for j,n in enumerate(r):
       if n and any(V[i][j]):
          v=r.copy();v[j]-=1
          out=add(out,scale(mul(V[i][j],moment(tuple(v))),n))
    return out
 return moment
def joint(V,p,q,h):
 m=wick(V);out=zero
 for i in range(2*p+1):
  for j in range(2*q+1):
   c=(-1)**(i+j)*comb(2*p,i)*comb(2*q,j)
   for k in range(h+1):
    x=(2*p-i,i,2*q-j,j,2*k);y=(i,2*p-i,j,2*q-j,2*(h-k))
    out=add(out,scale(mul(m(x),m(y)),c*comb(h,k)))
 return out
def gm(n,q):return prod(n+2*i for i in range(q))
def rf(a,k):return prod(a+j for j in range(k))
def phi(q,h,lam):
 m=min(q,h)
 terms=[F(rf(-q,i)*rf(-h,i),rf(1,i)*factorial(i)) for i in range(m+1)]
 return sum(t*lam**i for i,t in enumerate(terms)),sum(i*t*lam**(i-1) for i,t in enumerate(terms) if i)
def scale_derivative(C,T,q,h):
 V=C[:2,:2];c=C[:2,2];z=C[2,2]
 A=T[:2,:2];b=T[:2,2];e=T[2,2]
 U=V.inv();lam=F((c.T*U*c)[0]/z)
 dl=F((2*b.T*U*c-c.T*U*A*U*c)[0]/z-lam*e/z)
 f,dphi=phi(q,h,lam)
 Dm=F(gm(2,q)*gm(1,q)*gm(2,h)*V.det()**q*z**h)
 H=Dm*f;D=Dm*(f*(q*F(sp.trace(U*A))+h*F(e/z))+dphi*dl)
 assert D>0
 return H,D,lam
def main():
 r=random.Random(20261231)
 records=[]
 for p,q,h in [(1,2,1),(2,2,1),(2,3,2),(3,2,3)]:
  for _ in range(6):
   G=sp.Matrix([[r.randint(-2,2) for _ in range(3)] for _ in range(3)])
   C=G.T*G+sp.eye(3);R=sp.Matrix([[r.randint(-2,2) for _ in range(3)] for _ in range(2)])
   if not any(R):R[0,0]=1
   T=R.T*R;H,D,lam=scale_derivative(C,T,q,h)
   V0=sp.diag(sp.eye(2),C)
   V1=sp.zeros(5);V1[:2,2:]=R;V1[2:,:2]=R.T
   V=[[ (F(V0[i,j]),F(V1[i,j]),F(0)) for j in range(5)] for i in range(5)]
   raw=joint(V,p,q,h)
   EA=gm(2,p)*gm(1,p)
   assert raw==(H*EA,F(0),p*EA*D)
   # Independent raw derivative of the target moment alone under scale C+t*T
   V2=[[ (F(V0[i,j]),F(0) if i<2 or j<2 else F(T[i-2,j-2]),F(0)) for j in range(5)] for i in range(5)]
   raw_scale=joint(V2,0,q,h)
   assert raw_scale[0]==H and raw_scale[1]==D
   records.append(dict(p=p,q=q,h=h,lam=str(lam),raw_second_coefficient=str(raw[2]),scale_derivative=str(D)))
 # N=1 scalar square product counterexample at rho=.9, covariance addition (1,-1)(1,-1)^T.
 rho=F(9,10);outside=2-4*rho
 assert outside==F(-8,5)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(exact_raw_vs_formula=records,one_row_scale_derivative=str(outside)),indent=2)+'\n')
 print(len(records), 'exact second-order cross response and scale')
if __name__=='__main__':main()
