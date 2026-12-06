import sympy as s
import json
from pathlib import Path
if not __debug__: raise RuntimeError('Run without -O')
N,j,p,y=s.symbols('N j p y',real=True)
e0=s.Rational(5,2)+s.Rational(81,50)*p
B=s.Rational(18,5)*p-5
C=s.Rational(5,2)+2*p
Q=e0-B*y+C*y*y
T=e0*(N-j)*(N-1-j)-B*j*(N-j)+C*j*(j-1)
checks=[]
def eq(name,l,r):
 assert s.factor(s.simplify(l-r))==0,(name,s.factor(l-r));checks.append(name)
lo=361*j*j-(342*N+19)*j+N*(81*N+44)
hi=361*j*j-(342*N+19)*j+(N-1)*(81*N+125)
eq('lower endpoint coefficient certificate',T.subs(p,N-1),(N-1)*lo/50)
eq('upper endpoint coefficient certificate',T.subs(p,N),N*hi/50)
eq('lower discriminant',s.discriminant(lo,j),361-50540*N)
eq('upper discriminant',s.discriminant(hi,j),180861-50540*N)
eq('affine interpolation',T,(N-p)*T.subs(p,N-1)+(p-N+1)*T.subs(p,N))
assert 180861-50540*4<0;checks.append('all N>=4 discriminant threshold')
for NN in range(4,9):
 poly=s.Poly(s.expand((1+y)**(NN-2)*Q),y)
 for jj in range(NN+1):
  eq(f'coefficient N{NN} j{jj}',poly.nth(jj),s.binomial(NN,jj)*T.subs({N:NN,j:jj})/(NN*(NN-1)))
# Explicit formerly missing p=9/2 certificate: N=5, n=3, remaining exponent1/2.
co=s.Poly(s.expand((1+y)**3*Q.subs(p,s.Rational(9,2))),y).all_coeffs()[::-1]
assert all(x>0 for x in co);checks.append('p9/2 all six coefficients positive')
d=s.Rational(1,4);e1=s.Rational(5,4)-s.Rational(9,10)*p;e2=(5+4*p)/32;c0=(1-p)*d
initial=e1-e0*c0
first=e1-e0*d
second=e2/d-e1
eq('subunit initial positive polynomial',initial,(81*p*p-136*p+125)/200)
eq('subunit low-p margin',first,(125-261*p)/200)
eq('subunit derivative margin',second,(56*p-25)/40)
assert s.Rational(25,56)<s.Rational(125,261);checks.append('subunit two-range overlap')
eq('subunit initial discriminant',s.discriminant(81*p*p-136*p+125,p),-22004)
# Negative-exponent inverse density coefficient identity, rational tests covering subunit range.
for pp in [s.Rational(1,4),s.Rational(1,2),s.Rational(3,4)]:
 r=pp-1
 for k in range(1,7):
  eq(f'signed beta coefficient p{pp} k{k}',s.binomial(r,k)*d**k/s.factorial(k-1),r*d*(-d)**(k-1)*s.rf(1-r,k-1)/(s.rf(2,k-1)*s.factorial(k-1)))
# Beta(2-p,p) inverse first moment: gamma recurrence in elementary parameters.
eq('inverse beta moment',((2-p)+p-1)/((2-p)-1),1/(1-p))
L=s.symbols('L',real=True)
eq('p0 direct transform',((1+L/4)**(p-1)*(e0+e1*L+e2*L*L)).subs(p,0),s.Rational(5,2)*(1+L/4))
result={'status':'PASS','exact_checks':len(checks),'checks':checks,'p9_2_coefficients_in_y':[str(x) for x in co],'scope':'Finite symbolic identity checks supplement the analytic all-p proofs; no unbounded computational scan.'}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
