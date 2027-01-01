"""Independent exact algebra replay on rational fixtures of width-four reduction."""
import sympy as s
import json,ast,random
from math import prod
from itertools import product,permutations
from pathlib import Path
rng=random.Random(20270101)
q=s.symbols('q')
data=json.loads(Path('central_squared_general.json').read_text())
MM=s.zeros(4)
for k,v in data[-1]['central_poly_basis'].items():
 i,j=ast.literal_eval(k);MM[i,j]=MM[j,i]=s.sympify(v)/(2 if i!=j else 1)
# Verify the unit-target boundary independently against the exact Dec31 formula.
U=s.Matrix([1,s.symbols('e1'),s.symbols('e2'),s.symbols('e3')])
phi1=(U.T*MM.subs(q,1)*U)[0]
assert s.expand(phi1-(1+U[1]+s.Rational(5,3)*U[2]+5*U[3]))==0
def coeff(poly,z):
 return s.Matrix([s.expand(poly).coeff(z,j) for j in range(4)])
def trial(i):
 sigma,z=s.symbols('sigma z')
 rho=[s.Rational(rng.randint(-9,9),10) for _ in range(3)]
 # rational unit v from stereographic parametrization
 t=s.Rational(rng.randint(-4,4),5);y=s.Rational(rng.randint(-4,4),5);d=1+t*t+y*y
 v=s.Matrix([2*t/d,2*y/d,(1-t*t-y*y)/d])
 u=s.Matrix([s.Rational(rng.randint(-4,4),3) for _ in range(4)])
 K=s.zeros(4,3)
 for k in range(3):K[k,k]=rho[k]
 V=s.eye(4)+sigma*u*u.T;W=s.eye(3)+sigma*v*v.T;KK=K+sigma*u*v.T
 # det V det(W+z KK^TV^-1 KK), direct 3x3 determinant.
 central=s.cancel(V.det()*(W+z*KK.T*V.inv()*KK).det())
 A=s.expand(central)
 ar=[r*r for r in rho];ua=s.Matrix(u[:3]);a0=u[3]**2
 F0=prod(1+a*z for a in ar);fs=[prod(1+ar[k]*z for k in range(3) if k!=j) for j in range(3)]
 fij={(j,k):prod(1+ar[l]*z for l in range(3) if l not in (j,k)) for j in range(3) for k in range(j+1,3)}
 L=(1+z)*sum(v[j]**2*fs[j] for j in range(3))
 F1=sum((ua[j]**2+v[j]**2+2*z*rho[j]*ua[j]*v[j])*fs[j] for j in range(3))
 F2=(1+z)*((ua.dot(ua))*sum(v[j]**2*fs[j] for j in range(3))-z*sum((rho[k]*v[j]*ua[k]-rho[j]*v[k]*ua[j])**2*fij[j,k] for j,k in fij))
 assert s.expand(A-(F0+sigma*F1+sigma*sigma*F2+a0*sigma*(F0+sigma*L)))==0
 # independent simplex quadratic identity, with arbitrary t_i ensuring u_i=r_i v_i t_i.
 ts=[s.Rational(rng.randint(-5,5),3) for j in range(3)]
 ua=s.Matrix([rho[j]*v[j]*ts[j] for j in range(3)])
 F1=sum((ua[j]**2+v[j]**2+2*z*rho[j]*ua[j]*v[j])*fs[j] for j in range(3))
 F2=(1+z)*(ua.dot(ua)*sum(v[j]**2*fs[j] for j in range(3))-z*sum((rho[k]*v[j]*ua[k]-rho[j]*v[k]*ua[j])**2*fij[j,k] for j,k in fij))
 W0=coeff(F0,z);V1=coeff(F1,z);V2=coeff(F2,z);LL=coeff(L,z)
 U1=[coeff(f,z) for f in fs];Z1=[coeff(z*f,z) for f in fs];Ls=[coeff((1+z)*f,z) for f in fs];Zd={j:coeff(z*(1+z)*f,z) for j,f in fij.items()}
 qv=s.Rational(rng.randint(1,40),10);M=MM.subs(q,qv);m=M*W0;ml=M*LL
 n=rng.randrange(1,7);hh=qv;gamma=qv-2;D=prod(hh+1+j for j in range(3))
 T=[hh*D]+[prod(n-j for j in range(k))*prod(hh+1+j for j in range(k-1,3)) for k in range(1,5)]
 zz=[0]+[(gamma+j)*T[j]+j*T[j-1] for j in range(1,5)]
 m1=zz[2]*m+zz[3]*ml;m2=zz[3]*m+zz[4]*ml
 k0=zz[1]*W0.dot(m)+zz[2]*W0.dot(ml)
 direct=V1.dot(m1)+V2.dot(m2)+k0
 w=[x*x for x in v];mix=0
 for j,k,l in product(range(3),repeat=3):
  v1=zz[2]*m+zz[3]*M*Ls[l];v2=zz[3]*m+zz[4]*M*Ls[l]
  g=U1[j].dot(v1);hh=Z1[j].dot(v1);c=Ls[k].dot(v2)
  k00=zz[1]*W0.dot(m)+zz[2]*W0.dot(M*Ls[l])
  zzterm=g*(ar[j]*ts[j]**2+1)+2*ar[j]*hh*ts[j]+k00+ar[j]*ts[j]**2*c
  if j!=k:
   dd=Zd[tuple(sorted([j,k]))].dot(v2)
   zzterm-=s.Rational(1,2)*dd*(ar[k]*ts[k]-ar[j]*ts[j])**2
  mix+=w[j]*w[k]*w[l]*zzterm
 assert s.expand(mix-direct)==0
 return dict(q=str(qv),n=n,rho=list(map(str,rho)),v=list(map(str,v)))
if __name__=='__main__':
 out=[trial(i) for i in range(12)]
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
 print('PASS 12 direct symbolic scale and simplex identities; unit power exact')
