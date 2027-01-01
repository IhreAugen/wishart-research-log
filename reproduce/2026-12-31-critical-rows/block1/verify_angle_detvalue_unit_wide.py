"""Coefficient certificates at a fixed smaller complex radius U, not GIG averaged.

Entire q=Zg≥0,t=ZU≥0 domain, for each enumerated integer h. Algebraic exact
only in finite set of h; no all-h claim. Independent direct circle expansion
checks the Schur weights and 16 complete determinant rational values.
"""
from math import comb,factorial
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from pathlib import Path
import random,json

@lru_cache(None)
def facts(j,a):
 c=factorial(2*j-a)//(factorial(a)*factorial(j-a)**2)
 assert c==sum(comb(j,k)**2*comb(k,a) for k in range(a,j+1))
 p=c if j==0 else F(c)*(1+F(a*a,2*j-a))
 assert F(p).denominator==1
 return c,int(p)
def conv(A,B):
 R=defaultdict(int)
 for (a,b),v in A.items():
  for (c,d),w in B.items():R[(a+c,b+d)]+=v*w
 return R
def coeffs(h):
 m=[2**(h-j)*factorial(h)*comb(h,j)//factorial(j) for j in range(h+1)]+[0,0]
 A={};B={};C={};D={}
 for j in range(h+1):
  for a in range(j+1):
   c,p=facts(j,a);k=(a,j-a)
   A[k]=m[j]*(a+2)*c
   B[k]=(j+1)*m[j+1]*(a+2)*c
   C[k]=(j+1)*(j+2)*m[j+2]*(a+2)*c
   D[k]=(m[j]+2*(j+1)*m[j+1])*p
 return [{k:v for k,v in R.items() if v} for R in (A,B,C,D)]
def cert(h):
 A,B,C,D=coeffs(h)
 R=conv(A,D);AC=conv(A,C);BB=conv(B,B)
 for k in set(AC)|set(BB):R[(k[0]+1,k[1])]+=4*(AC.get(k,0)-BB.get(k,0))
 assert all(v>0 for v in R.values())
 assert len(R)==(2*h+1)*(2*h+2)//2
 return dict(h=h,coefficient_count=len(R),min_bitlength=min(v.bit_length() for v in R.values()))

def direct(h,q,t):
 m=[2**(h-j)*factorial(h)*comb(h,j)//factorial(j) for j in range(h+1)]+[0,0]
 # Independent direct angular radius formula and its derivative wrt q.
 mu=[];dm=[]
 for j in range(h+2):
  mu.append(sum(comb(j,k)**2*(q+t)**k*t**(j-k) for k in range(j+1)))
  dm.append(sum(comb(j,k)**2*k*(q+t)**(k-1)*t**(j-k) for k in range(1,j+1)))
 A=sum(m[j]*(2*mu[j]+q*dm[j]) for j in range(h+1))
 B=sum((j+1)*m[j+1]*(2*mu[j]+q*dm[j]) for j in range(h+1))
 C=sum((j+1)*(j+2)*m[j+2]*(2*mu[j]+q*dm[j]) for j in range(h+1))
 D=sum((m[j]+2*(j+1)*m[j+1])*(2*mu[j]+(2*q+4*t)*dm[j]-dm[j+1]) for j in range(h+1))
 return A,B,C,D
def evaluate(R,q,t):return sum(v*q**a*t**b for (a,b),v in R.items())
def main():
 r=random.Random(12231);checks=[]
 for h in [1,2,3,4,6,10,17,32]:
  for _ in range(2):
   q=F(r.randint(1,15),r.randint(1,11));t=F(r.randint(1,11),r.randint(1,13))
   aa=tuple(evaluate(R,q,t) for R in coeffs(h));bb=direct(h,q,t)
   assert aa==bb
   A,B,C,D=aa;val=A*D+4*q*(A*C-B*B);assert val>0
   checks.append(dict(h=h,q=str(q),t=str(t),positive=True))
 H=[]
 for h in range(1,65):
  H.append(cert(h))
  if h%8==0:print(h,H[-1],flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(replay=checks,certificate=H),indent=2)+'\n')
if __name__=='__main__': main()
