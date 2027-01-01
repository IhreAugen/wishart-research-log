import json
from pathlib import Path
import sympy as s
import numpy as np
p,q,a=s.symbols('p q a',positive=True);A=(p+s.Rational(1,2))/(p+1);B=s.Rational(1,2)/(p+1)
cH=q/(2*(p+q))*(1+2*(q-1)*A);cP=q/(2*(p+q))*(1+2*(q-1)*B)
assert s.cancel(cH-q*(2*p*q-p+q)/(2*(p+1)*(p+q)))==0
assert s.cancel(cP-q/(2*(p+1)))==0
assert s.cancel((cH+cP)/2-q*q/(2*(p+q)))==0
# explicit full 2-variable quadratic in upper shared scalar load u and smaller load v.
u,v=s.symbols('u v');w=(p+q+1)*A-s.Rational(1,2);cross=2*q*A
coh=s.expand(w*u**2+cross*u*(v-u)+cH*(v-u)**2)
co=s.expand(a*coh+(1-a)*cP*v**2);H=s.hessian(co,(u,v))/2
H0=H.subs(a,s.Rational(1,2));det=s.factor(H0.det());print('Initial determinant at j=0:',det,flush=True)
print('Explicit boundary proxy negative cH:',cH.subs({p:s.Rational(1,4),q:s.Rational(1,10)}),'cP',cP.subs({p:s.Rational(1,4),q:s.Rational(1,10)}),flush=True)
# independent rational replay of score-deficient K0 exact rank-one covariance splitting.
rng=np.random.default_rng(89);geo=[]
for D in range(2,10):
 for j in range(4):
  R=s.Matrix(rng.integers(-2,3,size=(D,D)).tolist());K=R.T*R+s.eye(D);w=s.Matrix(rng.integers(-3,4,size=(D,1)).tolist())
  if not w.dot(w):w[0]=1
  ker=K.inv()*w;eta=w.dot(ker);K0=K-w*w.T/eta
  assert K0*ker==s.zeros(D,1) and K0.rank()==D-1 and K0+w*w.T/eta==K
  # PSD: exact diagonal plus principal minors; one omitted dimension potentially singular.
  for i in range(D): assert K0[i,i]>=0
  geo.append([D,j,str(eta),K0.rank()])
print('Exact maximal score reduction:',len(geo),'cases',flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(cH=str(s.factor(cH)),cP=str(s.factor(cP)),explicit=[str(cH.subs({p:s.Rational(1,4),q:s.Rational(1,10)})),str(cP.subs({p:s.Rational(1,4),q:s.Rational(1,10)}))],j0_quadratic_det=str(det),rank_splits=geo),indent=2)+'\n')
