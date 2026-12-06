import sympy as s
import json
from pathlib import Path
if not __debug__:raise RuntimeError('Do not run with -O')
a,p,A,B,c,u,w,z=s.symbols('a p A B c u w z',real=True)
E=A+u*u*z;D=B+w*w*z;C=c+u*w*z
checks=[]
def eq(n,x,y):
 v=s.factor(s.simplify(s.together(x-y)));assert v==0,(n,v);checks.append(n)
# Differentiate using the product rule, separating the common positive factor D^(p-2).
raw=(p-1)*w*w*(a*E*D+2*p*C*C)+D*(a*(u*u*D+E*w*w)+4*p*C*u*w)
sos=a*(D*u+2*p*C*w/a)**2+p*(a*(E*D-C*C)+(a-2)*(a+2*p)*C*C/a)*w*w
eq('general derivative SOS',raw,sos)
eq('covariance determinant along ray',E*D-C*C,A*B-c*c+z*(A*w*w+B*u*u-2*c*u*w))
eq('ray determinant coefficient SOS',A*w*w+B*u*u-2*c*u*w,B*(u-c*w/B)**2+(A-c*c/B)*w*w)
for pp in [s.Rational(1,4),s.Rational(1,2),s.Rational(3,2),s.Rational(7,3),4]:
 P=D**(pp-1)*(a*E*D+2*pp*C*C)
 eq(f'direct fractional derivative p={pp}',s.diff(P,z),D**(pp-2)*sos.subs(p,pp))
# Exact signed covariance example inherited from round15.
sub={a:s.Rational(5,2),A:1,B:1,c:-s.Rational(9,10),u:s.Rational(1,2),w:s.Rational(1,2)}
C0=s.Matrix([[1,-s.Rational(9,10)],[-s.Rational(9,10),1]]);v=s.Matrix([s.Rational(1,2),s.Rational(1,2)])
Sigma=(C0+v*v.T).row_join(v).col_join(v.T.row_join(s.Matrix([[1]])))
for i in [1,2,3]:
 assert Sigma[:i,:i].det()>0;checks.append(f'example SPD minor{i}')
examples={}
for pp in [s.Rational(1,2),s.Rational(3,2),s.Rational(7,3)]:
 P=(D**(pp-1)*(a*E*D+2*pp*C*C)).subs(sub)
 vals={}
 for tt in [s.Rational(1,2),1,2]:
  ratio=s.simplify(P.subs(z,s.Integer(1)/(1+2*tt))/P.subs(z,1))
  assert bool(ratio>0) and bool(ratio<1);checks.append(f'strict tilt example p={pp},t={tt}')
  vals[str(tt)]=str(ratio)
 mean=s.simplify(2*s.diff(P,z).subs(z,1)/P.subs(z,1))
 assert bool(mean>0);checks.append(f'positive weighted mean gap p={pp}')
 examples[str(pp)]={'tilt_ratios':vals,'weighted_mean_gap':str(mean)}
# Integral sign orientation: positive power = positive mixture of 1-exp(-tZ).
h=s.symbols('h',positive=True)
eq('Bernstein fractional constant',h/s.gamma(1-h),-1/s.gamma(-h))
eq('p0 boundary',raw.subs(p,0),a*D*D*u*u)
rr=p-1; dd=s.Rational(1,4); e0=s.Rational(5,2)+s.Rational(81,50)*p; bb=s.Rational(9,10)*p-s.Rational(5,4); e2=(s.Rational(5,2)+2*p)/16
eq('interval density initial margin',e0*rr*dd-bb,(81*p*p-136*p+125)/200)
eq('interval density slope margin',e2-bb*rr*dd-e0*rr*dd*dd,9*p*(54-29*p)/800)
eq('initial quadratic discriminant',s.discriminant(81*p*p-136*p+125,p),-22004)
result={'status':'PASS','exact_checks':len(checks),'checks':checks,'examples':examples,'scope':'Algebraic identities and bounded examples. The proof separately uses positive Bernstein measures and Tonelli.'}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
