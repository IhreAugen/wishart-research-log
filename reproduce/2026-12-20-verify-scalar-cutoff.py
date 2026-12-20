from fractions import Fraction as F
from math import exp, pi, sqrt, gamma
from scipy.integrate import quad
fixtures=0
for a in [F(1,10),F(1,2),F(9,10)]:
 for r in [F(0),1/(2-a), (1+1/(2-a))/2]:
  af,rf=float(a),float(r)
  m=2**(af/2)*gamma((af+1)/2)/sqrt(pi)
  def direct(s, deriv=False):
   def f(x):
    y=x-s
    w=1-rf+rf*y*y
    return abs(x)**af*exp(-y*y/2)/sqrt(2*pi)*(y*(w-2*rf) if deriv else w)
   return quad(f,-float('inf'),0,epsabs=1e-13,epsrel=1e-12)[0]+quad(f,0,float('inf'),epsabs=1e-13,epsrel=1e-12)[0]
  assert abs((direct(.0001,True)/.0001)/(af*m)-float(1-r*(2-a)))<1e-6
  A=1-af/2; B=(1+af)/2
  for s in [.025,.25,.75,2.5,5]:
   def func(t): return exp(-s*s*t/2)*(1-3*rf*t+rf*s*s*t*t)
   val=quad(func,0,1,weight='alg',wvar=(A-1,B-1),epsabs=1e-13,epsrel=1e-12)[0]/(gamma(A)*gamma(B)/gamma(A+B))
   assert abs(direct(s,True)-af*m*s*val)<1e-8
   if 1-r*(2-a)>=0: assert val>0
   fixtures+=1
assert F(1)-F(3,4)*(2-F(1,2))==-F(1,8)
print(f'PASS: {fixtures} independent quadrature checks and exact counterexample sign')
