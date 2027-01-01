import sympy as s
from fractions import Fraction as F
from itertools import product
from math import comb
import numpy as np
q,a,b,r,w,z=s.symbols('q a b r w z')
M=s.Matrix([[1,2*q/3,q*(14*q+11)/15],[2*q/3,4*q*(q-1)/15,2*q*(q-1)*(2*q+1)/15],[q*(14*q+11)/15,2*q*(q-1)*(2*q+1)/15,q*(q-1)*(4*q*q-1)/30]])
m=M*s.Matrix([1,a+b,a*b]);c=m[0]+m[1]
L=s.Matrix([1,1+r,r]);vx=M*L;alpha,beta,gamma=vx
g3=(alpha+beta*b+c)*(alpha+beta*b)-a*(beta+gamma*b)**2
g2=(m[0]+m[1]*b)*(m[0]+m[1]*b+(m.T*L)[0])-a*(m[1]+m[2]*b)**2
def bernstein(P,vs):
    P=s.Poly(P,*vs);deg=P.degree_list()
    p=np.full(tuple(i+1 for i in deg),F(0),dtype=object)
    for ii,co in P.terms():p[ii]=F(co)
    for j,d in enumerate(deg):
      pp=np.moveaxis(p,j,0)
      for i in range(d,-1,-1):
        pp[i]=sum(pp[k]*F(comb(i,k),comb(d,k)) for k in range(i+1))
    return p,deg
for name,g in [('g2',g2),('g3',g3)]:
  P=s.Poly(s.expand(g.subs({r:(1-w)*a+w*b,q:1+s.Rational(11,6)*z})),a,b,w,z)
  bb,deg=bernstein(P,[a,b,w,z])
  flat=bb.ravel();print(name,deg,'num',len(flat),'min',min(flat),'negative',sum(x<0 for x in flat))
  if min(flat)<0:
    from itertools import product
    idx=np.unravel_index(np.argmin(bb),bb.shape);print('min at',idx)
