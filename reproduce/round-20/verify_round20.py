import sympy as s,json
from pathlib import Path
if not __debug__: raise RuntimeError('Run without -O')
a,p,r,N,j,y=s.symbols('a p r N j y');d=s.Rational(1,4)
e0=a+2*r*r*p;e1=d*(2*a-4*r*p);e2=d*d*(a+2*p)
checks=[]
def eq(name,x):
 if s.factor(x)!=0: raise AssertionError((name,s.factor(x)))
 checks.append(name)
eq('quadratic', e0+e1*y/d+e2*y*y/d**2-a*(1+y)**2-2*p*(y-r)**2)
eq('low initial',e1-e0*(1-p)*d-d*((a-2)*(1+p)+2*(1-p)**2+4*p*(1-r)+2*p*(1-p)*(1-r*r)))
eq('low range A',e1-e0*d-d*(a-(4*r+2*r*r)*p))
eq('low range B',e2/d-e1-d*((2+4*r)*p-a))
S=e2+e1*(p-1)*d-e0*(p-1)*d*d*(2-p)/2
eq('S a derivative',s.diff(S,a)-p*(p+1)/32)
eq('S r derivative',s.diff(S,r)-p*(p-1)*(r*(p-2)-2)/8)
eq('S base',S.subs({a:2,r:1})-p*(p-3)**2/16)
A=a*(1+p)-4*r*p+2*r*r*p*(p-1)
eq('A r derivative',s.diff(A,r)-4*p*(r*(p-1)-1))
eq('A endpoint',A.subs(r,1)-(a-2)*(1+p)-2*(p-1)**2)
Q=e0+e1*y+e2*y*y
bridge=[e0,(3*a+2*p*r*r-4*p*r)/4,(3*a+2*p-4*p*r)/16,(a+2*p)/64]
for i,c in enumerate(bridge):eq('bridge '+str(i),s.expand((1+d*y)*Q).coeff(y,i)-c)
U=(1+r)**2*j*j-(1+r)*(2*r*N+1-r)*j+r*r*N*(N-1)
eq('square completion',U-((1+r)**2*(j-(2*r*N+1-r)/(2*(1+r)))**2-r*N-(1-r)**2/4))
for n in range(4,8):
 poly=s.Poly((1+y)**(n-2)*(a*(1+y)**2+2*p*(y-r)**2),y)
 for k in range(n+1):eq(f'coefficient {n} {k}',poly.nth(k)-s.binomial(n,k)*(a*n*(n-1)+2*p*U.subs({N:n,j:k}))/(n*(n-1)))
eq('full r endpoint',8-8*r-(1-r)**2/2-(1-r)*(15+r)/2)
eq('boundary old a', (3*a-8*r-(1-r)**2/2).subs({a:s.Rational(5,2),r:s.sqrt(63)-7}))
Sigma=s.Matrix([[s.Rational(5,4),s.Rational(1,4)-r,s.Rational(1,2)],[s.Rational(1,4)-r,s.Rational(5,4),s.Rational(1,2)],[s.Rational(1,2),s.Rational(1,2),1]])
eq('det Sigma',Sigma.det()-(1-r*r))
eq('p0',(e0+e1*y+e2*y*y).subs(p,0)-a*(1+d*y)**2)
example=s.Poly((1+y)**2*(s.Rational(8,3)*(1+y)**2+7*(y-s.Rational(99,100))**2),y)
for k,c in enumerate([s.Rational(285821,30000),s.Rational(157921,15000),s.Rational(21407,10000),s.Rational(1621,150),s.Rational(29,3)]):eq('example coefficient '+str(k),example.nth(k)-c)
eq('example margin',8-8*s.Rational(99,100)-(1-s.Rational(99,100))**2/2-s.Rational(1599,20000))
D5=4*a-10*r-(1-r)**2/2
eq('refinement tail',D5.subs(a,(16*r-4*r*r-4)/3)-(7*r-5)*(7-5*r)/6)
eq('refinement small r',D5.subs({a:2,r:s.Rational(5,7)})-s.Rational(40,49))
eq('refinement old a',(3*a+4*r*r-16*r+4).subs({a:s.Rational(5,2),r:2-3*s.sqrt(2)/4}))
res={'status':'PASS','exact_checks':len(checks),'checks':checks}
Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res))
