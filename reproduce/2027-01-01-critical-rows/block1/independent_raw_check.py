"""Independent direct real-row Wick test of full critical-order polynomial.
The raw Wick reduction uses the prior Dec 31 exact verifier's general engine
(raw_wick_reference.py), not the new transfer/Bernstein machinery.
"""
from raw_wick_reference import determinant,power,mul,conditional
from fractions import Fraction as F
from math import prod
from pathlib import Path
import json,random
import sympy as sp
rng=random.Random(20270101)
def normalized_formula(q,rho,u,v):
 s=sp.symbols('s')
 C=sp.Matrix([[rho[0],0],[0,rho[1]],[0,0]])
 u=sp.Matrix(u);v=sp.Matrix(v)
 V=sp.eye(3)+s*u*u.T;W=sp.eye(2)+s*v*v.T;C=C+s*u*v.T
 X=sp.cancel(V.det()*W.det());Y=sp.cancel(sp.trace(W.adjugate()*C.T*V.adjugate()*C));Z=sp.cancel(V.det()*(C.T*V.inv()*C).det())
 M=sp.Matrix([[1,sp.Rational(2*q,3),sp.Rational(q*(14*q+11),15)],
              [sp.Rational(2*q,3),sp.Rational(4*q*(q-1),15),sp.Rational(2*q*(q-1)*(2*q+1),15)],
              [sp.Rational(q*(14*q+11),15),sp.Rational(2*q*(q-1)*(2*q+1),15),sp.Rational(q*(q-1)*(4*q*q-1),30)]])
 T=sp.Matrix([X,Y,Z])
 H=sp.Poly(sp.cancel(W.det()**(q-2)*(T.T*M*T)[0]),s)
 # central product E D_B² * E D_C^q, with N=3
 scale=prod(3-i+2*j for i in range(3) for j in range(2))*prod(3-i+2*j for i in range(2) for j in range(q))
 return [F(H.nth(j)*scale)/prod(3+2*k for k in range(j)) for j in range(H.degree()+1)]
def main():
 out=[]
 for q,trials in [(1,3),(2,8),(3,4)]:
  P=mul(power(determinant(3,[0,1,2]),2,3),power(determinant(3,[3,4]),q,3))
  print('q=',q,'raw monomials',len(P),flush=True)
  for i in range(trials):
   rho=[F(rng.choice([-9,-7,-3,0,2,5,9]),10) for j in range(2)]
   C=[[F(int(i==j)) for j in range(5)]for i in range(5)]
   for j in range(2):C[j][j+3]=C[j+3][j]=rho[j]
   u=[F(rng.randint(-5,5),3) for i in range(3)];v=[F(rng.randint(-5,5),3) for i in range(2)]
   if i==0:u=[F(1),F(-1),F(2)];v=[F(-2),F(1)]
   if i==1:u[2]=0
   if i==2:v=[F(0),F(0)]
   raw=conditional(P,C,u+v,3,True)
   exact=normalized_formula(q,rho,u,v)
   while len(raw)>1 and raw[-1]==0:raw.pop()
   assert raw==exact,(q,rho,u,v,raw,exact)
   row=dict(q=q,rho=list(map(str,rho)),u=list(map(str,u)),v=list(map(str,v)),coefficients=list(map(str,exact)))
   out.append(row); print('exact raw',q,i,flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
 print('PASS',len(out),'raw conditional polynomials')
if __name__=='__main__':main()
