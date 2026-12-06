import sympy as s,json
from pathlib import Path
if not __debug__:raise RuntimeError('Run without -O')
a,p,r,y,eta,E,C,D=s.symbols('a p r y eta E C D');checks=[]
def eq(name,e):
 if s.factor(e)!=0:raise AssertionError((name,s.factor(e)))
 checks.append(name)
R=E-C*C/D;beta=C*C/D**2
cond=a*(a+2)*R*R+2*(a+2)*R*beta*(a+2*p)*D+beta**2*(a+2*p)*(a+2*p+2)*D**2
Qgeneral=a*(a+2)*E*E*D*D+4*p*(a+2)*E*D*C*C+4*p*(p-1)*C**4
eq('conditional gamma recurrence',cond-Qgeneral/D**2)
Q=s.expand(Qgeneral.subs({E:1+y,D:1+y,C:y-r}))
cs=[a*(a+2)+4*p*(a+2)*r*r+4*p*(p-1)*r**4,4*a*(a+2)+8*p*(a+2)*r*(r-1)-16*p*(p-1)*r**3,6*a*(a+2)+4*p*(a+2)*(r*r-4*r+1)+24*p*(p-1)*r*r,4*(a+2*p)*(a+2-2*p*r),(a+2*p)*(a+2*p+2)]
for j,c in enumerate(cs):eq('quartic coefficient '+str(j),Q.coeff(y,j)-c)
c1,c2=cs[1:3]
eq('c1 r derivative',s.diff(c1,r)-(8*p*(a+2)*(2*r-1)-48*p*(p-1)*r*r))
eq('c1 a derivative',s.diff(c1,a)-(8*a+8+8*p*r*(r-1)))
eq('c1 reduction',c1.subs({a:s.Rational(8,3),r:s.Rational(1,2)})+2*(9*p*p+33*p-224)/9)
eq('c1 minimum',c1.subs({a:s.Rational(8,3),r:s.Rational(1,2),p:3})-s.Rational(88,9))
eq('c2 r derivative',s.diff(c2,r)-8*p*((a+2)*(r-2)+6*(p-1)*r))
eq('c2 derivative max',((a+2)*(r-2)+6*(p-1)*r).subs({a:s.Rational(8,3),r:s.Rational(1,2),p:3})+1)
eq('c2 a endpoint',s.diff(c2.subs(r,s.Rational(1,2)),a)-(12*a+12-3*p))
eq('c2 reduction',c2.subs({a:s.Rational(8,3),r:s.Rational(1,2)})-2*(9*p*p-30*p+112)/3)
eq('c2 minimum',c2.subs({a:s.Rational(8,3),r:s.Rational(1,2),p:2})-s.Rational(176,3))
Qeta=s.expand(Qgeneral.subs({E:1+eta+y,D:1+y,C:y-r}))
B=(1+y)*(a*(1+y)**2+2*p*(y-r)**2)
eq('eta identity',Qeta-Q-2*(a+2)*eta*B-a*(a+2)*eta**2*(1+y)**2)
for j,c in enumerate([a+2*p*r*r,3*a+2*p*r*r-4*p*r,3*a+2*p-4*p*r,a+2*p]):eq('cubic '+str(j),s.expand(B).coeff(y,j)-c)
ex=Qeta.subs({a:s.Rational(8,3),r:s.Rational(1,2),p:s.Rational(5,2),eta:s.Rational(1,2)})
for j,c in enumerate([s.Rational(743,16),45,s.Rational(1847,18),s.Rational(920,9),s.Rational(667,9)]):eq('example coefficient '+str(j),s.expand(ex).coeff(y,j)-c)
eq('example mass',ex.subs(y,s.Rational(1,4))-s.Rational(152035,2304))
eq('example atom',ex.subs(y,0)/(s.sqrt(s.Rational(5,4))*ex.subs(y,s.Rational(1,4)))-s.Rational(213984,760175)*s.sqrt(5))
eq('route failure p4',c1.subs({a:s.Rational(8,3),r:s.Rational(1,2),p:4})+s.Rational(104,9))
res={'status':'PASS','exact_checks':len(checks),'checks':checks};Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res))
