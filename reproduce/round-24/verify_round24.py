import sympy as s,json
from pathlib import Path
if not __debug__:raise RuntimeError('Run without -O')
a,p,r,y,A,t,v,eta=s.symbols('a p r y A t v eta');D=1+y
Q=a*(a+2)*D**4+4*p*(a+2)*D**2*(y-r)**2+4*p*(p-1)*(y-r)**4
H=s.Poly(s.expand(D**2*Q),y)
checks=[];tables={}
def eq(label,x):
 if s.expand(x)!=0:raise AssertionError(label)
 checks.append(label)
def certify(name,poly,da,dt,dv):
 cert=[];mins=[]
 for j in range(s.degree(poly,y)+1):
  original=s.expand(poly).coeff(y,j).subs({a:s.Rational(8,3)+A,p:4+t,r:v/2}).expand()
  P=s.Poly(original,A,t,v);levels=[];minrow=[];rebuild=0
  for k in range(da+1):
   matrix=[]
   for i in range(dt+1):
    row=[]
    for l in range(dv+1):
     z=sum(P.coeff_monomial(A**k*t**b*v**c)*s.binomial(i,b)/s.binomial(dt,b)*s.binomial(l,c)/s.binomial(dv,c) for b in range(i+1) for c in range(l+1))
     if z<=0:raise AssertionError((name,j,k,i,l,z))
     checks.append(f'{name} positive {j},{k},{i},{l}')
     row.append(str(z));rebuild+=A**k*z*s.binomial(dt,i)*t**i*(1-t)**(dt-i)*s.binomial(dv,l)*v**l*(1-v)**(dv-l)
    matrix.append(row)
   levels.append(matrix);minrow.append(str(min(s.Rational(z) for row in matrix for z in row)))
  eq(name+' reconstruct '+str(j),rebuild-original)
  cert.append(levels);mins.append(minrow)
 tables[name]={'degree_A':da,'degree_t':dt,'degree_v':dv,'entries':cert,'minimum_by_y_and_A':mins}
certify('base',D**2*Q,2,2,4)
B=D**3*(a*D**2+2*p*(y-r)**2)
certify('eta',B,1,1,2)
Qe=a*(a+2)*(D+eta)**2*D**2+4*p*(a+2)*(D+eta)*D*(y-r)**2+4*p*(p-1)*(y-r)**4
eq('eta identity',D**2*Qe-D**2*Q-2*(a+2)*eta*B-a*(a+2)*eta**2*D**4)
ex=s.Poly((D**2*Q).subs({a:s.Rational(8,3),r:s.Rational(1,2),p:s.Rational(9,2)}),y)
tables['example']={'a':'8/3','r':'1/2','p':'9/2','eta':'0','coefficients':[str(ex.nth(j)) for j in range(7)]}
for j in range(7):
 if ex.nth(j)<=0:raise AssertionError('example')
 checks.append('example positive '+str(j))
root=Path(__file__).parent
(root/'certificate.json').write_text(json.dumps(tables,indent=2))
(root/'results.json').write_text(json.dumps({'status':'PASS','checks':len(checks),'labels':checks},indent=2))
print('PASS',len(checks),'exact checks')
print(json.dumps({k:v.get('minimum_by_y_and_A',v) for k,v in tables.items()},indent=2))
