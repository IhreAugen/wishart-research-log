"""Exact direct Gaussian check for the newly swapped exponent placement p=3, q=2."""
from raw_wick_reference import determinant,power,mul,conditional
from fractions import Fraction as F
from math import prod
from pathlib import Path
import sympy as sp,json
def formula(p,rho,u,v):
 s=sp.symbols('s')
 K=sp.Matrix([[rho[0],0],[0,rho[1]],[0,0]])
 u=sp.Matrix(u);v=sp.Matrix(v)
 V=sp.eye(3)+s*u*u.T;W=sp.eye(2)+s*v*v.T;K=K+s*u*v.T
 X=sp.cancel(V.det()*W.det());Y=sp.cancel(sp.trace(W.adjugate()*K.T*V.adjugate()*K));Z=sp.cancel(V.det()*(K.T*V.inv()*K).det())
 q=sp.Integer(p)
 M=sp.Matrix([[1,2*q/3,q*(14*q+11)/15],[2*q/3,4*q*(q-1)/15,2*q*(q-1)*(2*q+1)/15],[q*(14*q+11)/15,2*q*(q-1)*(2*q+1)/15,q*(q-1)*(4*q*q-1)/30]])
 U=sp.Matrix([X,Y,Z]);H=sp.Poly(sp.cancel(V.det()**(p-2)*(U.T*M*U)[0]),s)
 central=prod(3-i+2*j for i in range(3) for j in range(p))*prod(3-i+2*j for i in range(2) for j in range(2))
 return [F(H.nth(j)*central)/prod(3+2*k for k in range(j)) for j in range(H.degree()+1)]
def main():
 p=3;P=mul(power(determinant(3,[0,1,2]),p,3),power(determinant(3,[3,4]),2,3));print('monomials',len(P),flush=True);out=[]
 for rho,u,v in [([F(9,10),F(3,5)],[F(-1),F(1,2),F(1,5)],[F(1),F(-2)]),([F(9,10),F(-9,10)],[F(-5,2),F(0),F(1,10)],[F(1),F(0)]),([F(1,5),F(9,10)],[F(0),F(1),F(2)],[F(-1,4),F(1,3)])]:
  C=[[F(int(i==j)) for j in range(5)] for i in range(5)]
  for j in range(2):C[j][j+3]=C[j+3][j]=rho[j]
  raw=conditional(P,C,u+v,3,True);pred=formula(p,rho,u,v)
  while len(raw)>1 and raw[-1]==0:raw.pop()
  assert raw==pred,(raw,pred)
  out.append(dict(rho=list(map(str,rho)),u=list(map(str,u)),v=list(map(str,v)),coefficients=list(map(str,raw))))
  print('PASS raw switched',len(out),flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
