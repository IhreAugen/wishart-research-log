"""Exact comparison: isotropic conditional two-row moments via compound-mode
difference and direct complex phase/Wick expansion in probe_nonunit_detvalue.
"""
import json,random
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
from probe_nonunit_detvalue import coefficient,amom,mul_linear,zero

def add(P,Q):
 R=P.copy()
 for ij,v in Q.items():R[ij]=R.get(ij,F(0))+v
 return {ij:v for ij,v in R.items() if v}
def mul(P,Q):
 R={}
 for (i,j),v in P.items():
  for (k,l),w in Q.items():
   ij=(i+k,j+l);R[ij]=R.get(ij,F(0))+v*w
 return {ij:v for ij,v in R.items() if v}
def scale(P,a):return {ij:v*a for ij,v in P.items() if v*a}
def radius(j,lam,variance,large):
 # E |lambda alpha+noise|^(2j), E|noise|^2=variance.
 R={}
 for k in range(j+1):
  c=F(comb(j,k)**2*factorial(j-k)*variance**(j-k)*lam**(2*k))
  if large:
   for l in range(k+1):R[(k-l,l)]=R.get((k-l,l),0)+c*comb(k,l)
  else:R[(k,0)]=R.get((k,0),0)+c
 return R
def diff_moment(p,lam,C):
 # Complex modes of B noise have variance C when real iid row residual variance C.
 R={}
 for j in range(2*p+1):
  R=add(R,scale(mul(radius(2*p-j,lam,C,True),radius(j,lam,C,False)),(-1)**j*comb(2*p,j)))
 return R
def scalar_phase(h,z1,z2,C):
 # Z complex residual has variance 2C. Its mean is (z1-i z2)alpha+(z1+i z2)beta.
 # Independent circle phases give exact even powers of each modulus.
 Z=z1*z1+z2*z2; R={}
 for i in range(h+1):
  for j in range(h-i+1):
   k=h-i-j
   t=F(factorial(h)**2,factorial(i)**2*factorial(j)**2*factorial(k))*Z**(i+j)*(2*C)**k
   # alpha is larger: (U+g)^i U^j.
   for l in range(i+1):R[(i-l+j,l)]=R.get((i-l+j,l),0)+t*comb(i,l)
 return R
def integrate(P):
 degree=max(j for i,j in P);R=[F(0)]*(degree+1)
 for (i,j),v in P.items():R[j]+=v*F(factorial(i),2**i)
 return R

def main():
 r=random.Random(111); count=0; samples=[]
 for p,h in [(1,1),(2,1),(2,2),(3,3),(4,1)]:
  for _ in range(8):
   lam=r.randint(1,4);C=r.randint(1,4);z1=r.randint(-3,3);z2=r.randint(-3,3);s=r.randint(1,4)
   wide=diff_moment(p,lam,C); assert all(v>=0 for v in wide.values())
   S=scalar_phase(h,z1,z2,s)
   R=integrate(mul(wide,S))
   raw=coefficient([[lam,0,z1],[0,lam,z2]],[[C,0,0],[0,C,0],[0,0,s]],p,h)
   assert R+[0]*(len(raw)-len(R))==raw,(p,h,R,raw)
   count+=1
   samples.append([p,h,lam,C,z1,z2,s,list(map(str,R))])
 # Several independent wide targets and a JOINT scalar phase average.
 # In residual variables 2 and 3 take independent proper Gaussians of
 # variance 2 and 4. The shared phase is averaged once, not separately.
 W=mul(diff_moment(2,2,1),diff_moment(3,1,3))
 H={zero:(1,0)}
 l1=[(1,0),(1,0),(1,0),(0,0),(0,0)]
 l2=[(0,-2),(0,2),(0,0),(1,0),(0,0)]
 H=mul_linear(H,l1)
 for _ in range(2):H=mul_linear(H,l2)
 J={}
 for (i,j,a,b,c),v in H.items():
    assert c==0
    factor=(v[0]**2+v[1]**2)*2**a*factorial(a)*4**b*factorial(b)
    for k in range(i+1):
        key=(i-k+j,k);J[key]=J.get(key,0)+factor*comb(i,k)
 total=integrate(mul(W,J))
 assert all(v>=0 for v in total)
 out=dict(independent_direct_replay_count=count,fixtures=samples,
          two_wide_joint_scalar_phase_polynomial_positive=all(v>=0 for v in total),
          two_wide_joint_scalar_coefficients=list(map(str,total)))
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(count,'direct check')
if __name__=='__main__':main()
