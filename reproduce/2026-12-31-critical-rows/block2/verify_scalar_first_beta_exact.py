"""Exact scalar-first Poisson/Beta scalar-pair representation for integer
exponents, checked against independent raw noncentral matrix Gram Wick.
Also checks the differentiation in v (positive measure convolution) exactly
against all integer readout powers in selected finite fixtures.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb,factorial,prod
from pathlib import Path
import json,sys,random
import sympy as sp
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'block1'))
from verify_integer_rankone_scale import polyraw

def add(P,Q):
 out=list(P)+[F(0)]*max(0,len(Q)-len(P))
 for i,v in enumerate(Q):out[i]+=v
 return out
def scale(P,a):return[a*x for x in P]
def mul(P,Q):
 R=[F(0)]*(len(P)+len(Q)-1)
 for i,p in enumerate(P):
  for j,q in enumerate(Q):R[i+j]+=p*q
 return R
def power(P,k):
 Q=[F(1)]
 for _ in range(k):Q=mul(Q,P)
 return Q
def trim(P):
 R=P[:]
 while len(R)>1 and R[-1]==0:R.pop()
 return R
def compositions(s,n):
 if n==1:yield(s,);return
 for i in range(s+1):
  for tail in compositions(s-i,n-1):yield(i,)+tail
def coeff_mult(k,I):return F(factorial(k),prod(factorial(i) for i in I))
def rowmoment(meanb,meanz,corr):
 @lru_cache(None)
 def m(i,j):
  if i==j==0:return [F(1)]
  if i:
   R=[F(0)]+scale(m(i-1,j),meanb)
   if i>=2:R=add(R,scale(m(i-2,j),i-1))
   if j:R=add(R,scale(m(i-1,j-1),j*corr))
  else:
   R=[F(0)]+scale(m(0,j-1),meanz)
   if j>=2:R=add(R,scale(m(0,j-2),j-1))
  return trim(R)
 return m
def scalar_pair_p(q,h,n,u,b,t,rho):
 # polynomial in sqrt(v), then even powers become v.
 f=rowmoment(u*t,b*t,rho);g=rowmoment(0,0,rho)
 R=[F(0)]
 for I in compositions(q,n):
  for J in compositions(h,n):
   co=coeff_mult(q,I)*coeff_mult(h,J)
   P=f(2*I[0],2*J[0])
   for i,j in zip(I[1:],J[1:]):P=mul(P,g(2*i,2*j))
   R=add(R,scale(P,co))
 assert all(a==0 for a in R[1::2])
 return trim(R[::2])
def compound_moments(h,l):
 # J rate l*(1-v), jumps chi-square_2. cumulants 2^k k! lambda.
 out=[[F(1)]]
 for n in range(h):
  R=[F(0)]
  for k in range(n+1):
   R=add(R,scale(mul([l,-l],out[n-k]),comb(n,k)*2**(k+1)*factorial(k+1)))
  out.append(trim(R))
 return out
def normalized_pair_with_jump(q,h,n,u,b,t,rho):
 jump=compound_moments(h,b*b*t*t/2)
 R=[F(0)]
 for j in range(h+1):
  R=add(R,scale(mul(scalar_pair_p(q,h-j,n,u,b,t,rho),jump[j]),comb(h,j)))
 m=prod(n+2*j for j in range(q))
 return trim(scale(R,F(1,m)))
def poisson_moments(n,x):
 # E[J^j], J Poisson(rate x), via factorial moments.
 R=[F(1)]
 S=[1]
 for d in range(1,n+1):
  S=[0]+[(S[j-1] if j else 0)+(j*S[j] if j<len(S) else 0) for j in range(1,d+1)]
  R.append(sum(F(c)*x**j for j,c in enumerate(S)))
 return R
def beta_poisson(P,n,q,l):
 nu=F(n,2);assert len(P)<=q+1
 J=sp.symbols('J')
 pol=sp.Integer(0)
 for k,v in enumerate(P):
  rat=prod(nu+k+i for i in range(q-k))
  pol+=sp.Rational(v)/sp.Rational(rat)*prod(J+sp.Rational(nu+k+i) for i in range(q-k))
 pol=sp.Poly(pol,J)
 Jmom=poisson_moments(q,l)
 return sum(F(c)*Jmom[deg[0]] for deg,c in pol.terms())
def main():
 rng=random.Random(12231);records=[]
 for n,k,q,h in [(2,2,1,2),(2,2,2,1),(2,2,2,3),(2,2,3,2),(3,3,2,2),(4,2,3,1),(3,2,4,3)]:
  for _ in range(3):
   rho=F(rng.choice([2,4,7,9]),10)
   u=[F(rng.randint(-3,3),2) for _ in range(k)]
   b=F(rng.randint(-3,3),2);t=F(rng.choice([1,2,3]),2)
   # c=(rho,0,...), so u_parallel=u0 and z=t^2||u_perp||^2.
   c=[rho]+[F(0)]*(k-1);z=t*t*sum(x*x for x in u[1:])
   P=normalized_pair_with_jump(q,h,n,u[0],b,t,rho)
   assert len(P)<=q+1
   # Exact identity (4), tested for polynomial readout T^h.
   lhs=[(q-i)*v for i,v in enumerate(P)]
   R=[F(0)]
   for j in range(h+1):
    # convolution with tau, moment increments chi2_2. j=0 coefficient 1.
    wt=1 if j==0 else rho*rho*2**j*factorial(j)
    R=add(R,scale(normalized_pair_with_jump(q-1,h-j,n,u[0],b,t,rho),q*comb(h,j)*wt))
   assert trim(lhs)==trim(R),(q,h,lhs,R)
   rep=beta_poisson(P,n,q,z/2)
   coeff=polyraw(n,k,q,h,c,u,b)
   K=prod(prod(n-i+2*j for j in range(q)) for i in range(k))
   orig=sum(v*t**(2*i) for i,v in enumerate(coeff))/K
   assert orig==rep,(n,k,q,h,orig,rep)
   records.append(dict(n=n,k=k,q=q,h=h,rho=str(rho),u=list(map(str,u)),b=str(b),t=str(t),V_polynomial=list(map(str,P)),value=str(orig)))
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(raw_beta_poisson_replay=records,exact_measure_identity=len(records)),indent=2)+'\n')
 print(len(records),'exact original vs Poisson/Beta and positive-measure derivative checks')
if __name__=='__main__':main()
