import sympy as s,json
from math import comb
from pathlib import Path
assert __debug__, 'Do not use -O'
a,p,r,y,A,t,v,eta=s.symbols('a p r y A t v eta');D=1+y
Q=sum(8*s.binomial(3,k)*s.rf(a/2+k,3-k)*s.ff(p,k)*(D+eta)**(3-k)*D**(3-k)*(y-r)**(2*k) for k in range(4))
H=D*Q
P=s.Poly(s.expand(H.subs({a:s.Rational(8,3)+A,p:4+t,r:v/2})),y,eta,A,t,v)
checks=0;tables=[];mins=[]
for h in range(4):
 dt=3-h;dv=6-2*h
 for j in range(8-h):
  for k in range(4):
   coeff=s.expand(P.as_expr()).coeff(y,j).coeff(eta,h).coeff(A,k)
   data=[];reb=0
   for i in range(dt+1):
    for l in range(dv+1):
     z=sum(P.coeff_monomial(y**j*eta**h*A**k*t**b*v**c)*s.Rational(comb(i,b),comb(dt,b))*s.Rational(comb(l,c),comb(dv,c)) for b in range(i+1) for c in range(l+1))
     assert z>=0,(h,j,k,i,l,z)
     checks+=1;data.append(str(z))
     reb+=z*s.binomial(dt,i)*t**i*(1-t)**(dt-i)*s.binomial(dv,l)*v**l*(1-v)**(dv-l)
   assert s.expand(reb-coeff)==0
   checks+=1;tables.append({'eta':h,'y':j,'A':k,'degree_t':dt,'degree_v':dv,'entries':data})
   mins.append({'eta':h,'y':j,'A':k,'min':str(min(map(s.Rational,data)))})
# Full degree coverage, independent moment derivative, tilt determinant.
assert s.expand(P.as_expr()-sum(s.expand(P.as_expr()).coeff(y,j).coeff(eta,h).coeff(A,k)*y**j*eta**h*A**k for h in range(4) for j in range(8-h) for k in range(4)))==0
E,C,D0,z=s.symbols('E C D0 z')
F=(1+2*(E-C*C/D0)*z)**p*(1+2*E*z)**(-a/2-p)
M=-s.diff(F,z,3).subs(z,0)
formula=sum(8*s.binomial(3,k)*s.rf(a/2+k,3-k)*s.ff(p,k)*E**(3-k)*(C*C/D0)**k for k in range(4))
assert s.simplify(M-formula)==0
checks+=2
example=[str(s.expand(H.subs({a:s.Rational(8,3),p:s.Rational(9,2),r:s.Rational(1,2),eta:0})).coeff(y,j)) for j in range(8)]
root=Path(__file__).parent
(root/'certificate.json').write_text(json.dumps(tables,indent=2))
(root/'results.json').write_text(json.dumps({'status':'PASS','checks':checks,'positive_entries':sum(sum(int(bool(s.Rational(z)>0)) for z in x['entries']) for x in tables),'polynomial_blocks':len(tables),'minima':mins,'example':example},indent=2))
print('PASS',checks,'checks;',len(tables),'blocks;',sum(len(x['entries']) for x in tables),'positive rational entries; example',example)
