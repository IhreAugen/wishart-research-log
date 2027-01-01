"""Exact normalized central pair polynomial, l=2, any positive integer
wider exponent p, arbitrary smaller real exponent q.
Uses heat recurrence and 2-column determinant-tilt/diagonal chi moments.
"""
import sympy as s
from math import comb
from pathlib import Path
from noncentral_heat_integer import heat
from fractions import Fraction
import json
def central(N,p):
 q=s.symbols('q');d=N+2*q;lam1,lam2=s.symbols('l1 l2')
 P=heat(N,2,p)
 # P=sum A_{a,b} e1^a e2^b with a+b<=p (e0 zero-index factors omitted)
 phi=0
 for I,co in P.items():
  a=I.count(1);b=I.count(2)
  # D_C^b tilt: central determinant b-moment
  detmom=s.prod((d-i+2*j) for i in range(2) for j in range(b))
  for j in range(a+1):
   i=a-j
   m1=s.prod(d+2*b+2*k for k in range(i))
   m2=s.prod(d+2*b+2*k for k in range(j))
   c=s.Rational(co.numerator,co.denominator)*comb(a,j)*detmom*m1*m2
   k1=i+b;k2=j+b
   phi+=c*lam1**k1*lam2**k2*(1-lam1)**(p-k1)*(1-lam2)**(p-k2)
 phi=s.Poly(s.expand(phi/s.prod(N-i+2*j for i in range(2) for j in range(p))),lam1,lam2)
 # Recover homogeneous e1^a e2^b (e0^(p-a-b)) by triangular symmetric
 # monomial elimination, use largest λ1 degree then λ2.
 Q={};R=phi
 while not R.is_zero:
  (i,j),c=R.terms()[0]
  assert i>=j
  a=i-j;b=j;assert a+b<=p
  Q[a,b]=s.factor(c)
  R=s.Poly(R.as_expr()-c*(lam1+lam2)**a*(lam1*lam2)**b,lam1,lam2)
 return phi,{str(key):str(v) for key,v in sorted(Q.items())}
if __name__=='__main__':
 out=[]
 for p in range(1,7):
  P,Q=central(3,p)
  q=s.symbols('q');a,b=s.symbols('l1 l2')
  # q=0 independence; q=1 unit-target formula from Dec31.
  assert s.expand(P.as_expr().subs(q,0)-1)==0
  assert s.expand(P.as_expr().subs(q,1)-(1+s.Rational(2*p,3)*(a+b)+s.Rational(2*p*(2*p+1),6)*a*b))==0
  if p==2:
   old=json.loads(Path('central_squared_general.json').read_text())[1]
   raw=s.Integer(0);e=[1,a+b,a*b]
   import ast
   for k,v in old['central_poly_basis'].items():
    i,j=ast.literal_eval(k);raw+=s.sympify(v)*e[i]*e[j]
   assert s.expand(raw-P.as_expr())==0
  rec=dict(p=p,terms=len(Q),central_basis=Q);out.append(rec);print("p",p,"terms",len(Q),flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
