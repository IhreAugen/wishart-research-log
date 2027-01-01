"""Finite SPD spectral-average failure for positive integer scalar exponent h=4."""
import sympy as S
import math,json
from pathlib import Path
from verify_arbitrary_scalar_threshold import moment
t,x,y,u,L,rho,g,E=S.symbols("t x y u L rho g E")
w=x*t+y*(1-t)
M,M1,M2,_=[m.subs("w",w) for m in moment(2,4)]
F0=(2+u*u*w)*M+(4*rho*rho+4*rho*u*w)*M1+4*rho*rho*w*M2
F1=(x*(1-t)+y*t)*(M+2*rho*rho*M1)+x*y*(u*u*M+4*rho*u*M1+4*rho*rho*M2)
p=S.expand(sum(coef*S.rf(S.Rational(1,2),j[0])/S.factorial(j[0]) for j,coef in S.Poly(F0+L**2*F1,t).terms()))
p=p.subs({u:S.Rational(-5,2),L:100,rho:S.Rational(999,1000)})
p0=p.subs(y,1);x0=S.Rational(1,1000);x1=S.Rational(2,1000)
d=S.diff(p0,x).subs(x,x0);diff=p0.subs(x,x1)-p0.subs(x,x0)
assert d<0 and diff<0
P,rem,variables=S.symmetrize(p,[x,y],formal=True);assert rem==0
e1,e2=[v[0] for v in variables]
q=S.expand(sum(coef*2**j[0]*math.factorial(j[0]) for j,coef in S.Poly(P.subs({e1:2*g+E,e2:g*g}),E).terms()))
assert min(S.Poly(q,g).coeffs())>0
result=dict(N=2,h=4,L=100,u="-5/2",rho="999/1000",x0=str(x0),x1=str(x1),y=1,derivative=str(d),difference=str(diff),determinant_conditioned_polynomial=str(q))
Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n")
print(result)
