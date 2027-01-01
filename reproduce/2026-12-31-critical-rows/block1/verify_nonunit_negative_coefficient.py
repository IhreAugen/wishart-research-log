"""Exact negative coefficient, but positive derivative: independent GIG raw
row Wick replay vs complex phases for p=2,h=1. No covariance limit."""
from probe_nonunit_detvalue import coefficient
from functools import lru_cache
from fractions import Fraction as F
from math import comb
import sympy as sp
from pathlib import Path
import json

g,y=sp.symbols('g y',positive=True)
rho=sp.Rational(99,100)
# A=e_2 column length y, other A column has independent standard parallel
# coefficient and signed perpendicular g/y. Absorb parallel Gaussian in B1
# first-row variance; all physical rows remain independent given y,g.
def row_moment(C,mean):
 @lru_cache(None)
 def f(k):
  if all(v==0 for v in k):return sp.Integer(1)
  i=next(j for j,v in enumerate(k) if v);r=list(k);r[i]-=1
  out=mean[i]*f(tuple(r))
  for j,c in enumerate(r):
   if c and C[i][j]:
    rr=r.copy();rr[j]-=1
    out+=c*C[i][j]*f(tuple(rr))
  return sp.expand(out)
 return f
f=row_moment([[2,0,0],[0,1,rho],[0,rho,1]],[0,y/10,-y/5])
k=row_moment([[1,0,0],[0,1,rho],[0,rho,1]],[g/y,0,0])
Fraw=0
for i in range(5):
 for j in range(2):
  Fraw+=(-1)**i*comb(4,i)*f((4-i,i,2*j))*k((i,4-i,2*(1-j)))
@lru_cache(None)
def mu(j):
 if j==0:return sp.Integer(1)
 if j==-1:return 1/g
 if j>=1:return sp.expand((2*(j-1)+1)*mu(j-1)+g*g*mu(j-2))
 return sp.expand((mu(j+2)-(2*(j+1)+1)*mu(j+1))/g**2)
out=0
for term in sp.expand(Fraw).as_ordered_terms():
 pow=term.as_powers_dict().get(y,0)
 assert pow%2==0
 out+=term/y**pow*mu(int(pow/2))
P=sp.Poly(sp.expand(out),g)
Pother=coefficient([[1,0,0],[0,F(1,10),F(-1,5)]],[[1,0,0],[0,1,F(99,100)],[0,F(99,100),1]],2,1)
assert P.as_expr()==sum(sp.Rational(v)*g**i for i,v in enumerate(Pother))
assert P.nth(3)<0
assert P.diff().count_roots(0,sp.oo)==0
assert 79956**2-4*1044*8539692<0
out=dict(p=2,h=1,rho="99/100",L=[["1","0","0"],["0","1/10","-1/5"]],
         raw_conditional_polynomial=str(P.as_expr()),coefficients=list(map(str,Pother)),
         positive_root_count_derivative=0,quadratic_discriminant=79956**2-4*1044*8539692)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
