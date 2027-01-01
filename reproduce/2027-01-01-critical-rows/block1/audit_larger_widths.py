"""Exact direct checks of the general adjacent geometry at l=2,3,4."""
import sympy as s
from math import prod
import random,json,ast
from pathlib import Path
rng=random.Random(20270101);q=s.symbols('q')
records=json.loads(Path('central_squared_general.json').read_text())+[json.loads(Path('central_squared_l4.json').read_text())]
out=[]
for data in records:
 l=data['l'];N=data['N'];M=s.zeros(l+1)
 for k,v in data['central_poly_basis'].items():
  i,j=ast.literal_eval(k);M[i,j]=M[j,i]=s.sympify(v)/(2 if i!=j else 1)
 if l==1:continue
 e=s.Matrix([1]+list(s.symbols('e1:'+str(l+1))))
 expected=1+sum(prod(4+j for j in range(i))/s.Integer(prod(N-j for j in range(i)))*e[i] for i in range(1,l+1))
 assert s.expand((e.T*M.subs(q,1)*e)[0]-expected)==0
 assert s.expand((e.T*M.subs(q,0)*e)[0]-1)==0
 for trial in range(30):
  rho=[s.Rational(rng.randint(-9,9),10) for i in range(l)]
  u=s.Matrix([s.Rational(rng.randint(-4,4),3) for i in range(l+1)])
  # rational unit v, using stereographic projection onto S^{l-1}, to avoid square roots.
  raw=[s.Rational(rng.randint(-4,4),5) for i in range(l-1)];dd=1+sum(x*x for x in raw)
  v=s.Matrix([2*x/dd for x in raw]+[(2-dd)/dd])
  assert v.dot(v)==1
  sigma=s.Rational(rng.randint(0,20),7);z=s.Rational(rng.randint(-5,10),4)
  K=s.zeros(l+1,l)
  for i in range(l):K[i,i]=rho[i]
  V=s.eye(l+1)+sigma*u*u.T;W=s.eye(l)+sigma*v*v.T;K=K+sigma*u*v.T
  lhs=s.cancel(V.det()*(W+z*K.T*V.inv()*K).det())
  ar=[x*x for x in rho];ua=s.Matrix(u[:l]);a0=u[l]**2
  f=lambda missing:prod(1+z*ar[j] for j in range(l) if j not in missing)
  E=f([]);L=(1+z)*sum(v[j]**2*f([j]) for j in range(l))
  F1=sum((ua[j]**2+v[j]**2+2*z*rho[j]*ua[j]*v[j])*f([j]) for j in range(l))
  F2=(1+z)*(ua.dot(ua)*sum(v[j]**2*f([j]) for j in range(l))-z*sum((rho[k]*v[j]*ua[k]-rho[j]*v[k]*ua[j])**2*f([j,k]) for j in range(l) for k in range(j+1,l)))
  rhs=E+sigma*F1+sigma*sigma*F2+a0*sigma*(E+sigma*L)
  assert lhs==rhs
 out.append(dict(N=N,l=l,direct_exact_scale_checks=30,unit_power_formula=True,zero_power_formula=True))
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print('PASS',out)
