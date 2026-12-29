import sympy as s
x,t,rho=s.symbols('x t rho',real=True);tau=1-rho
q=[s.Integer(2),x+1,x*x]
# multiply by d in Gamma(1+d,1) tilt basis
def d(p):return s.expand((x-1)*p-x*s.diff(p,x))
def mul(p,c):return s.expand(c*p+tau*d(p))
def tail(p):
 return s.expand(sum(v*s.factorial(j) for (j,),v in s.Poly(p.subs(x,x+t)-p,x).terms()))
for j in range(3):print('P',j,s.factor(tail(mul(q[j],2))))
for j in range(2):
 a=q[j]; da=q[j+1]-a
 C=mul(a,2)+rho*mul(da,2-2*tau)
 A=mul(a,4)+tau*mul(da,4+2*rho)
 E=mul(da,2+2*rho)
 print('j',j,'conditional C',s.factor(C),'A',s.factor(A),'E',s.factor(E))
 C,A,E=map(tail,(C,A,E))
 print('tails',s.factor(C),s.factor(A),s.factor(E))
 print('det tail',s.factor(C*A-rho*tau*E**2))
 print('det/t^2 by t',s.Poly(s.cancel((C*A-rho*tau*E**2)/t**2),t))
print('W0',s.factor(tail(mul(q[1],4))))
