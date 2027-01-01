from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from itertools import product
import numpy as np
from fractions import Fraction as F
from math import comb
import sys,itertools,time
R,a,b,w,Q,t=ring('a,b,w,Q,t',QQ);q=Q
C=lambda x,y=1:R.domain.convert(F(x,y))
M=[[R(1),q*C(2,3),q*(14*q+11)*C(1,15)],
 [q*C(2,3),4*q*(q-1)*C(1,15),2*q*(q-1)*(2*q+1)*C(1,15)],
 [q*(14*q+11)*C(1,15),2*q*(q-1)*(2*q+1)*C(1,15),q*(q-1)*(4*q*q-1)*C(1,30)]]
dot=lambda A,B:sum(x*y for x,y in zip(A,B))
mv=lambda A:[dot(row,A) for row in M]
W=[R(1),a+b,a*b];r=a*(1-w)+b*w;L=[R(1),1+r,r];m=mv(W);l=mv(L)
def prod(A):
 ret=R(1)
 for x in A:ret*=x
 return ret
def plus_scaled(A,x,B,y):return [x*i+y*j for i,j in zip(A,B)]
def coeffs(n0):
 n=R(n0) if n0<4 else R(4)+t
 d=q-C(1,2);D=prod(d+1+j for j in range(3));T=[d*D]+[prod(n-j for j in range(i))*prod(d+1+j for j in range(i-1,3)) for i in range(1,5)]
 z=[R(0)]+[(q-2+j)*T[j]+j*T[j-1] for j in range(1,5)]
 return z
def gap(n0):
 z=coeffs(n0);v=plus_scaled(m,z[2],l,z[3]);mv2=plus_scaled(m,z[3],l,z[4]);k0=z[1]*dot(W,m)+z[2]*dot(W,l)
 alpha,beta,gamma=v;c=mv2[0]+mv2[1];d=mv2[1]+mv2[2]
 g1=alpha+beta*b;g2=alpha+beta*a
 l1=b*w;l2=a*(1-w);D1=g1+c+d*l1;D2=g2+c+d*l2
 k1=a*(beta+gamma*b)**2*w;k2=b*(beta+gamma*a)**2*(1-w)
 vv=d*a*b*(beta+gamma*b)*(beta+gamma*a)*w*(1-w)
 c0=g1*w+g2*(1-w)+k0
 DD=D1*D2-d*d*l1*l2; quad=z[2]*dot(W,m)+2*z[3]*dot(W,l)+z[4]*dot(L,l)
 return {"D1":D1,"D2":D2,"detD":DD,"detG":c0*DD-D2*k1-D1*k2+2*vv,"quad":quad}
def bernstein(P,jdim=4):
 deg=P.degrees()
 p=np.full(tuple(i+1 for i in deg),F(0),dtype=object)
 for ii,co in P.items():p[ii]=F(int(co.numerator),int(co.denominator))
 for j,dg in enumerate(deg[:jdim]):
  pp=np.moveaxis(p,j,0)
  for i in range(dg,-1,-1):pp[i]=sum(pp[k]*F(comb(i,k),comb(dg,k)) for k in range(i+1))
 return p,deg
for n0 in range(1,5):
 for name,P in gap(n0).items():
  st=time.monotonic()
  print('n',n0,name,'expanded',len(P),P.degrees(),'sec',time.monotonic()-st,flush=True)
  B,deg=bernstein(P)
  print('n',n0,name,'Bernstein min',min(B.ravel()),'negative',sum(c<0 for c in B.ravel()),'total',B.size,'sec',time.monotonic()-st,flush=True)
  negs=np.argwhere(B<0)
  print('first negative indices',negs[:15].tolist(),flush=True)
