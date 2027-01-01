"""Independent rational identity and certificate-basis audit.
Does not rely on the Bernstein proof for these direct algebraic checks.
"""
from fractions import Fraction as F
from math import prod, comb
from itertools import product
import sympy as s
import random,json
from pathlib import Path
from verify_adjacent_square import tensor_bernstein
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
rng=random.Random(20270101)
def M(q):
 return s.Matrix([[1,2*q/3,q*(14*q+11)/15],[2*q/3,4*q*(q-1)/15,2*q*(q-1)*(2*q+1)/15],[q*(14*q+11)/15,2*q*(q-1)*(2*q+1)/15,q*(q-1)*(4*q*q-1)/30]])
def check_matrix():
 z=s.symbols('s')
 for i in range(24):
  r1,r2=[s.Rational(rng.randint(-9,9),10) for j in range(2)]
  u1,u2,u3=[s.Rational(rng.randint(-3,3),2) for j in range(3)]
  y=s.Rational(rng.randint(-8,8),10)
  v1=2*y/(1+y*y);v2=(1-y*y)/(1+y*y)
  a,b=r1*r1,r2*r2;w=v1*v1;A=u1*u1+u2*u2;Z=u3*u3;r=b*w+a*(1-w)
  U=s.Matrix([u1,u2,u3]);V=s.Matrix([v1,v2]);K=s.Matrix([[r1,0],[0,r2],[0,0]])
  B=s.eye(3)+z*U*U.T;C=s.eye(2)+z*V*V.T;K=K+z*U*V.T
  raw=s.Matrix([s.cancel(B.det()*C.det()),s.cancel(s.trace(C.adjugate()*K.T*B.adjugate()*K)),s.cancel(B.det()*(K.T*B.inv()*K).det())])
  W0=s.Matrix([1,a+b,a*b]);L=s.Matrix([1,1+r,r])
  W1=s.Matrix([A+1,b*(u1*u1+v1*v1)+a*(u2*u2+v2*v2)+2*r1*u1*v1+2*r2*u2*v2,2*r1*b*u1*v1+2*r2*a*u2*v2])
  T=(r2*v1*u1+r1*v2*u2)**2;W2=s.Matrix([A,A+T,T])
  pred=W0+z*W1+z*z*W2+Z*z*(W0+z*L)
  assert all(s.expand(x)==0 for x in raw-pred)
  q=s.Rational(rng.randint(1,30),7);N=rng.randrange(1,20);h=q-s.Rational(1,2)
  D=prod(h+1+j for j in range(3))
  T0=h*D
  Ts=[T0]+[prod(N-k for k in range(j))*prod(h+1+k for k in range(j-1,3)) for j in range(1,5)]
  zs=[0]+[(q-2+j)*Ts[j]+j*Ts[j-1] for j in range(1,5)]
  MM=M(q);m=MM*W0;l=MM*L
  c=[0]+[s.expand(((raw.T*MM*raw)[0]-((W0+z*W1+z*z*W2).T*MM*(W0+z*W1+z*z*W2))[0])).coeff(z,j) for j in range(1,5)]
  vstar=zs[2]*m+zs[3]*l;mstar=zs[3]*m+zs[4]*l
  alpha,beta,gamma=vstar;C0=mstar[0]+mstar[1];D0=mstar[1]+mstar[2]
  g1=alpha+beta*b;g2=alpha+beta*a
  pstar=s.Matrix([r2*v1,r1*v2]);Astar=s.diag(g1+C0,g2+C0)+D0*pstar*pstar.T
  kstar=s.Matrix([r1*(beta+gamma*b)*v1,r2*(beta+gamma*a)*v2]);cc=g1*w+g2*(1-w)+zs[1]*(W0.T*m)[0]+zs[2]*(W0.T*l)[0]
  U0=s.Matrix([u1,u2]);G=(U0.T*Astar*U0)[0]+2*(kstar.T*U0)[0]+cc
  QQ=zs[2]*(W0.T*m)[0]+2*zs[3]*(W0.T*l)[0]+zs[4]*(L.T*l)[0]
  assert sum(zs[j]*c[j] for j in range(1,5))==2*Z*G+Z*Z*QQ
  Gdet=Astar.row_join(kstar).col_join(s.Matrix([[kstar[0],kstar[1],cc]])).det()
  J=Astar.det();D1=g1+C0+D0*b*w;D2=g2+C0+D0*a*(1-w)
  J2=D1*D2-D0*D0*a*b*w*(1-w)
  Jstar=cc*J2-D2*a*(beta+gamma*b)**2*w-D1*b*(beta+gamma*a)**2*(1-w)+2*D0*a*b*(beta+gamma*b)*(beta+gamma*a)*w*(1-w)
  assert J==J2 and Gdet==Jstar
 return 24
def check_basis():
 RR,*vs=ring('a,b,w,Q,t',QQ)
 # Independent closed binomial sums for all coefficients of 15 random polynomials.
 checks=0
 for jj in range(15):
  deg=[rng.randint(1,4) for _ in range(5)]
  P=RR.from_dict({ix:QQ(rng.randint(-4,4),rng.randint(1,8)) for ix in product(*[range(d+1) for d in deg]) if rng.random()<.35})
  true_deg=P.degrees()
  dim=3+(jj%2);p,dd=tensor_bernstein(P,dim)
  assert dd==true_deg
  for idx in product(*[range(d+1) for d in dd]):
   expected=F(0)
   for ix,co in P.items():
    if ix[dim:]!=idx[dim:] or any(ix[j]>idx[j] for j in range(dim)):continue
    expected+=F(int(co.numerator),int(co.denominator))*prod(F(comb(idx[j],ix[j]),comb(dd[j],ix[j])) for j in range(dim))
   assert p[idx]==expected
   checks+=1
 return checks
if __name__=='__main__':
 a=check_matrix();b=check_basis()
 out=dict(independent_rational_matrix_schur_replays=a,independent_closed_binomial_basis_coefficients=b)
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
 print('PASS',out)
