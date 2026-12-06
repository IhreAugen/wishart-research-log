import sympy as s,json
from pathlib import Path
if not __debug__:raise RuntimeError('Run without -O')
a,p,r,d,eta,L,z,t,h=s.symbols('a p r d eta L z t h'); checks=[]
def eq(name,e):
 if s.factor(e)!=0:raise AssertionError((name,s.factor(e)))
 checks.append(name)
e0=a+2*p*r*r;e1=d*(2*a-4*p*r);e2=d*d*(a+2*p)
Q=e0+e1*L+e2*L*L
eq('base moment',Q-a*(1+d*L)**2-2*p*(d*L-r)**2)
eq('eta exact moment',a*(1+eta+d*L)*(1+d*L)+2*p*(d*L-r)**2-Q-a*eta*(1+d*L))
eq('small initial',(e1-e0*(1-p)*d)/d-((a-2)*(1+p)+2*(1-p)**2+4*p*(1-r)+2*p*(1-p)*(1-r*r)))
eq('small range A',(e1-e0*d)/d-a+(4*r+2*r*r)*p)
eq('small range B',(e2/d-e1)/d-(2+4*r)*p+a)
S=e2+e1*(p-1)*d-e0*(p-1)*d*d*(2-p)/2
eq('S r derivative',s.diff(S/d**2,r)-2*p*(p-1)*(r*(p-2)-2))
eq('S a derivative',s.diff(S/d**2,a)-p*(p+1)/2)
eq('S r endpoint',(S/d**2).subs(r,1)-p*(a*(p+1)+2*p*p-14*p+16)/2)
eq('S base',(S/d**2).subs({a:2,r:1})-p*(p-3)**2)
for j,c in enumerate([e0,d*(3*a+2*p*r*r-4*p*r),d*d*(3*a+2*p-4*p*r),d**3*(a+2*p)]):eq('bridge '+str(j),s.expand((1+d*L)*Q).coeff(L,j)-c)
# beta ODE integrand identity: zero integral is derivative of beta-weighted endpoint-vanishing term
ss=s.symbols('ss')
# derivative of t^(1-ss)(1-t)^(1+ss)/(1+zt), divided by beta density t^-ss(1-t)^ss
ibp=((1-ss)*(1-t)-(1+ss)*t)/(1+z*t)-z*t*(1-t)/(1+z*t)**2
ode=-z*(1+z)*t/(1+z*t)**2+(1+(1-ss)*z)/(1+z*t)-1
eq('beta ODE',ode-z*ibp)
G,Gp=s.symbols('G Gp');F=1+ss*z*G
Fp=ss*G+ss*z*Gp
odeG=(1-(1+(1-ss)*z)*G)/(z*(1+z))
eq('F ODE',Fp.subs(Gp,odeG)-ss*F/(1+z))
# reconstruct original six entries without square roots: covariance scaling identities
sig,A,B,C,u,v=s.symbols('sig A B C u v',positive=True)
d0=v*v/(sig*B);eta0=A*v*v/(u*u*B)-1;r0=-C*v/(u*B)
sx2=u*u*B/(v*v)
eq('original XX',sx2*(1+eta0+d0)-A-u*u/sig)
eq('original YY',B*(1+d0)-B-v*v/sig)
eq('original XY',u*B/v*(d0-r0)-C-u*v/sig)
eq('original XZ squared',sx2*sig*d0-u*u)
eq('original YZ squared',B*sig*d0-v*v)
Mat=s.Matrix([[1+eta+d,d-r,s.sqrt(d)],[d-r,1+d,s.sqrt(d)],[s.sqrt(d),s.sqrt(d),1]])
eq('normalized determinant',Mat.det()-(1+eta-r*r))
for sign in [1,-1]:
 # s=+/-1/2 at d=4,t=0, exact all-d transform via elementary radical expression
 sval=s.Rational(sign,2); gg=(5**sval-1)/(4*sval)
 eq('d4 half power '+str(sign),1+4*sval*gg-5**sval)
# open region explicit point
M=s.Matrix([[s.Rational(7,4),-s.Rational(1,4),s.Rational(1,2)],[-s.Rational(1,4),s.Rational(5,4),s.Rational(1,2)],[s.Rational(1,2),s.Rational(1,2),1]])
eq('interior example determinant',M.det()-s.Rational(5,4))
eq('interior example Hstar',(3*a+4*r*r-16*r+4).subs(r,s.Rational(1,2))-(3*a-3))
# all d>1 example rational covariance d=4,eta=1/2,r=9/10
M2=s.Matrix([[s.Rational(11,2),s.Rational(31,10),2],[s.Rational(31,10),5,2],[2,2,1]])
eq('large d determinant',M2.det()-s.Rational(69,100))
res={'status':'PASS','exact_checks':len(checks),'checks':checks};Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res))
