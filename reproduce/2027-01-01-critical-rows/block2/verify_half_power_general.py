"""Independent geometry and differential-reduction checks plus numerical moment tests.
These are diagnostic checks, not the analytic proof of monotonicity.
"""
from pathlib import Path
from itertools import product
import json,math
import sympy as s
import numpy as np
import mpmath as mp
from scipy.special import hyp1f1,gammaln
from scipy.stats import qmc,norm
rng=np.random.default_rng(20270101)
# exact determinant volume identity independent of QR-based proof: E_rest fixed,
# use Gram projection adjugate rather than computing a chosen normal basis.
geom=[]
for N in range(2,8):
 for trial in range(5):
  while True:
   E=s.Matrix(rng.integers(-3,4,size=(N,N-1)).tolist())
   if E.rank()==N-1: break
  while True:
   u=s.Matrix(rng.integers(-3,4,size=(N-1,1)).tolist())
   if u.norm()!=0:break
  y=s.Matrix(rng.integers(-3,4,size=(N,1)).tolist()); co=int(rng.integers(-4,5));
  D0=(E.T*E).det();A=E+y*u.T
  detxy=s.det(A.row_join(y));assert detxy==s.det(E.row_join(y))
  D=(A.T*A).det()
  # rank-one map on exterior coordinates leads to degree<=2 even in normal coordinate.
  nu=E.T.nullspace()[0];k=nu.dot(nu)
  # choose a nonunit row-normal vector; subtract y normal component from y
  z=y-nu*(nu.dot(y)/k); t=s.symbols('t');A_t=E+(z+t*nu)*u.T
  Dt=s.expand((A_t.T*A_t).det(method='domain-ge'))
  assert s.Poly(Dt,t).degree()<=2
  assert s.Poly(Dt,t).coeff_monomial(t)==0
  assert s.Poly(Dt,t).coeff_monomial(t**2)>=0
  assert s.expand(Dt.subs(t,nu.dot(y)/k))-D==0
  # Map gradient coefficient in H via any path aligned with E(E^TE)^-1 u.
  m=E*(E.T*E).inv()*u;h=m.dot(m);assert h>0
  # rank-one perturbation determinant identity here is independent of exterior formula
  a=s.simplify(D0*h)
  target=s.expand(D0*(1+m.dot(z))**2+a*k*t*t)
  assert s.expand(Dt-target)==0,(N,trial)
  # explicit determinant conditional on last Gaussian column, coefficients exact for
  # powers 1..4, independent polynomial integration of normal scalar mean/variance.
  d=s.det(E.row_join(y))*co
  # E[(vZ+d)^(2p)] via explicit scalar normal moments. Polynomial in v^2=D.
  for p in range(1,5):
   V,Z=s.symbols('V Z');f=s.Poly(s.expand((V*Z+d)**(2*p)),Z)
   exact=sum(c*0 if i%2 else c*s.factorial2(i-1) for (i,),c in f.terms())
   expect=s.expand(exact.subs(V,s.sqrt(D)))
   ref=sum(s.binomial(2*p,2*j)*s.factorial2(2*p-2*j-1)*D**(p-j)*d**(2*j) for j in range(p+1))
   assert s.expand(expect-ref)==0
  geom.append({'N':N,'ell_test_any':True,'trial':trial,'D0':str(D0),'D':str(D)})
print('Geometry and normal expansion:',len(geom),'cases,',4*len(geom),'moment identities',flush=True)
# exact endpoint lower bound, symbolic chord evaluation and explicit factorization.
r,K,L,M=s.symbols('r K L M');f=r-1+(1+M*L)*K-r*L*K**2
assert s.expand(f-((1-K)*(r-1)+K*r*(1-L)+r*L*K*(1-K)+M*L*K))==0
# exact even sphere moment formulas in lifted dimensions for polynomial tests.
lift=0
for N in range(2,10):
 for j in range(8):
  for a,b in product(range(5),repeat=2):
   # original two-coordinate square moments with weight t^(2j)
   lhs=s.rf(s.Rational(1,2),a+j)*s.rf(s.Rational(1,2),b)/s.rf(s.Rational(N,2),a+b+j)
   rhs=s.rf(s.Rational(1,2),j)/s.rf(s.Rational(N,2),j)*s.rf(s.Rational(2*j+1,2),a)*s.rf(s.Rational(1,2),b)/s.rf(s.Rational(N+2*j,2),a+b)
   assert lhs==rhs;lift+=1
print('Exact weighted angular moments:',lift,flush=True)
# High precision independent special-function derivatives of J versus normal integration-by-parts formula.
mp.mp.dps=45

def mrm(r,xi):
 return mp.power(2,r/2)*mp.gamma((r+1)/2)/mp.sqrt(mp.pi)*mp.hyp1f1(-r/2,mp.mpf('.5'),-xi*xi/2)
def fun(r,b,t,mu):
 S=b*b+t*t
 return mp.power(S,r/2)*mrm(r,mu*t/mp.sqrt(S))
num=[];worst=mp.mpf(0);min_gap=mp.inf;min_K=mp.inf;max_K=mp.mpf(0)
for r_,b_,t_,mu_ in product(['1.0001','1.05','1.5','2','2.3','4.4','10.2'],['0','.3','1'],['.07','.8','2'],['0','.5','2','8']):
 r,b,t,mu=map(mp.mpf,(r_,b_,t_,mu_));S=b*b+t*t
 J=fun(r,b,t,mu);Jb=mp.diff(lambda x:fun(r,x,t,mu),b);Jt=mp.diff(lambda x:fun(r,b,x,mu),t)
 lap=(mp.diff(lambda x:fun(r,x,t,mu),b,2)+mp.diff(lambda x:fun(r,b,x,mu),t,2))/J
 Mr2=fun(r-2,b,t,mu);KK=(r-1)*S*Mr2/J;lam=b*b/S
 val=lap-(Jb/J)**2;ref=r/S*(r-1+(1+mu**2*lam)*KK-r*lam*KK**2)
 for x,y in [(Jb,r*(r-1)*b*Mr2),(val,ref)]:
  err=abs(x-y)/max(mp.mpf(1),abs(x),abs(y));worst=max(worst,err);assert err<mp.mpf('1e-35')
 assert -mp.mpf('1e-35')<=KK<=1+mp.mpf('1e-35') and val>=-mp.mpf('1e-35') and Jt>=-mp.mpf('1e-35')
 min_K=min(min_K,KK);max_K=max(max_K,KK);min_gap=min(min_gap,val*S/r)
 num.append([r_,b_,t_,mu_,mp.nstr(KK,14),mp.nstr(val*S/r,14)])
print('Independent hypergeometric differential replay:',len(num),'cases, worst error',mp.nstr(worst,5),flush=True)
# Failure on fractional wider exponent r<1: analytic pointwise criterion vs original spherical mean.
neg=[]
for r_,mu_ in product(['.2','.5','.9'],['0','1','3','6','10','20']):
 r=mp.mpf(r_);mu=mp.mpf(mu_);b=mp.mpf(0);t=mp.mpf(1)
 J=fun(r,b,t,mu);lap=(mp.diff(lambda z:fun(r,z,t,mu),b,2)+mp.diff(lambda z:fun(r,b,z,mu),t,2))/J
 ref=r*r-mu*mp.diff(lambda z:mrm(r,z),mu)/mrm(r,mu)
 assert abs(lap-ref)<mp.mpf('1e-35');neg.append([r_,mu_,mp.nstr(lap,16)])
assert all(float(x[2])<0 for x in neg if x[1]=='20')
print('Fractional differential criterion failures:',[x for x in neg if x[1]=='20'],flush=True)
record=dict(geometry=geom,exact_weighted_sphere_checks=lift,derivatives=num,worst_relative_error=str(worst),min_K=str(min_K),max_K=str(max_K),min_scaled_gap=str(min_gap),below_threshold_pointwise_only=neg)
Path(__file__).with_suffix('.json').write_text(json.dumps(record,indent=2)+'\n')
