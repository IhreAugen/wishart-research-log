import sympy as s
x,t,rho,d=s.symbols('x t rho d',real=True);u=s.symbols('u',nonnegative=True);tau=1-rho
q=[s.Integer(2),x+1,x*x];a=[2,2+d,(2+d)*(1+d)]
def shift(p):return s.expand((x-1)*p-x*s.diff(p,x))
def inv(poly):
 poly=s.Poly(poly,d);out=0;v=s.Integer(1)
 for i in range(poly.degree()+1):
  out+=poly.nth(i)*v;v=shift(v)
 return s.expand(out)
def tail(p):return s.expand(sum(v*s.factorial(j) for (j,),v in s.Poly(p.subs(x,x+t)-p,x).terms()))
def m(h,a,b):return s.expand(2**h*sum(s.binomial(h,j)*s.rf(a,j)*s.rf(b,h-j)*rho**(h-j) for j in range(h+1)))
for h in range(1,6):
 print('h=',h,flush=True)
 X=m(h,1+d/2,-d/2);Xm=X.subs(d,d-2);U=m(h,2+d/2,-d/2);V=m(h,1+d/2,1-d/2);W=m(h,2+d/2,1-d/2)
 for j in range(2):
  da=a[j+1]-a[j];C=tail(inv(a[j]*X+rho*da*Xm));A=tail(inv(a[j]*U+tau*da*W));E=tail(inv(da*V));det=s.factor(C*A-rho*tau*E**2)
  pol=s.Poly(s.cancel(det/t**2),t)
  print('j',j,'degree',pol.degree(), 'coeffs=',[s.factor(z) for z in pol.all_coeffs()],flush=True)
