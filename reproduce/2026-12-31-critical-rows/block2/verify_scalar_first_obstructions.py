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

def f_scalar():
 C=[[1,0,1,1],[0,1,2,-2],[1,2,6,-3],[1,-2,-3,6]]
 P=mul(mul(determinant(2,[0,1]),norm2(2,2)),norm2(2,3))
 v=[0,-1,1,-1]
 R=conditional(P,C,v,2,True)
 assert R[1]<0
 return dict(C=C,v=v,R=list(map(str,R)),scale_directional=str(2*R[1]))
def canonical_pair():
 rec=[]
 for p,q in [(1,1),(2,1),(2,2),(3,2)]:
    r=F(9,10);C=[[1,0,r,0],[0,1,0,r],[r,0,1,0],[0,r,0,1]]
    P=mul(power(determinant(2,[0,1]),p,2),power(determinant(2,[2,3]),q,2))
    R=conditional(P,C,[0,1,0,-1],2)
    assert R[1]<0
    rec.append(dict(p=p,q=q,normalized_scale_derivative=str(2*R[1]/R[0]),conditional_linear=str(R[1])))
 return rec
def rising(x,n):return prod(x+i for i in range(n))
def phi(h,k,a,l):
 terms=[F((-1)**(j+j)*comb(h,j)*comb(k,j)*factorial(j),1)/rising(a,j) for j in range(min(h,k)+1)]
 return sum(v*l**j for j,v in enumerate(terms)),sum(j*v*l**(j-1) for j,v in enumerate(terms) if j)
def score_symbolic_integer(p,h1,h2,rho):
 a=1+p;lam=rho*rho;f,df=phi(h1,h2,a,lam);r=df/f
 d1=F(h1,2*p+2*h1)*phi(h1-1,h2,a,lam)[0]/f
 d2=F(h2,2*p+2*h2)*phi(h1,h2-1,a,lam)[0]/f
 # t2 = rho + sqrt(1-rho²), supplied separately as rational by Pythagorean.
 return f,r,d1,d2
def singular_four():
 records=[]
 for p,h1,h2 in [(1,1,1),(1,2,3),(2,1,2),(2,2,2),(3,4,1),(4,2,3)]:
  t=F(1,100);rho=2*t/(1+t*t);sig=(1-t*t)/(1+t*t)
  c1=[1,0];c2=[rho,sig];C=[[1,0,1,rho],[0,1,0,sig],[1,0,1,rho],[rho,sig,rho,1]]
  u=[1,1];t1=1;t2=rho+sig
  b1=-F(p,h1)*t1;b2=-F(p,h2)*t2
  delta1=b1-t1;delta2=b2-t2
  f,r,d1,d2=score_symbolic_integer(p,h1,h2,rho)
  score=2*p+h1*b1*b1+h2*b2*b2+r*(2*rho*b1*b2-rho*rho*(b1*b1+b2*b2))-2*p*(delta1*delta1*d1+delta2*delta2*d2)
  P=mul(mul(power(determinant(2,[0,1]),p,2),power(norm2(2,2),h1,2)),power(norm2(2,3),h2,2))
  raw=conditional(P,C,[1,1,b1,b2],2);assert 2*raw[1]/raw[0]==score
  assert score<0
  records.append(dict(p=p,h1=h1,h2=h2,rho=str(rho),score=str(score)))
 return records
def fractional():
 mp.mp.dps=60;out=[]
 for p,h1,h2 in [('0.05','.12','.23'),('.4','1.5','.7'),('1.3','.3','2.8'),('2.7','4.2','.15'),('12.3','.4','.5')]:
  p=mp.mpf(p);h1=mp.mpf(h1);h2=mp.mpf(h2);a=1+p;rho=mp.mpf('0.0001');lam=rho*rho
  f=mp.hyp2f1(-h1,-h2,a,lam);r=h1*h2/a*mp.hyp2f1(1-h1,1-h2,a+1,lam)/f
  d1=h1/(2*p+2*h1)*mp.hyp2f1(1-h1,-h2,a,lam)/f
  d2=h2/(2*p+2*h2)*mp.hyp2f1(-h1,1-h2,a,lam)/f
  t1=1;t2=rho+mp.sqrt(1-rho*rho);b1=-p*t1/h1;b2=-p*t2/h2
  score=2*p+h1*b1*b1+h2*b2*b2+r*(2*rho*b1*b2-rho*rho*(b1*b1+b2*b2))-2*p*(d1*(b1-t1)**2+d2*(b2-t2)**2)
  assert score<0
  out.append(dict(p=str(p),h1=str(h1),h2=str(h2),rho=str(rho),score=str(score),ratio_to_linear=str(score/(-2*p*rho/(1+p)))))
 return out
def unequal():
 rng=random.Random(12231);rec=[]
 for n,k,l,p,q in [(2,2,1,1,2),(2,2,1,2,3),(3,3,2,1,1),(3,3,2,2,1),(3,3,2,1,2),(4,4,2,1,1)]:
  # One fixture per width/exponent: three directions, including mixed modes.
  C=[[F(int(i==j)) for i in range(k+l)] for j in range(k+l)]
  for i in range(l):C[i][k+i]=C[k+i][i]=F(rng.randint(1,9),10)
  P=mul(power(determinant(n,list(range(k))),p,n),power(determinant(n,list(range(k,k+l))),q,n))
  for v in [[F(rng.randint(-2,2)) for j in range(k+l)] for _ in range(2)]:
   if not any(v):v[0]=1
   R=conditional(P,C,v,n);assert R[1]>0
   rec.append(dict(n=n,k=k,l=l,p=p,q=q,v=list(map(str,v)),derivative=str(n*R[1]/R[0])))
 return rec
def main():
 a=f_scalar();print('finite SPD four block',a,flush=True)
 b=canonical_pair();print('canonical saturated',b,flush=True)
 c=singular_four();print('integer singular-limit formula replays',len(c),flush=True)
 d=fractional();print('fractional signs',len(d),flush=True)
 e=unequal();print('unequal-width strict positive raw',len(e),flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(finite_SPD_four=a,canonical_saturated=b,singular_four=c,fractional_formula=d,unequal_scale=e),indent=2)+'\n')
if __name__=='__main__':main()
