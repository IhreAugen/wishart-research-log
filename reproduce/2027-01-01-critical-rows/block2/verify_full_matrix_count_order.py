"""Independent exact angular/Gaussian count identity and QMC matrix-transform
replays with nonzero complementary loading. Diagnostics only."""
from pathlib import Path
import json,itertools
import sympy as s
import numpy as np
from scipy.stats import qmc,norm,beta,chi2
from scipy.special import hyp1f1,gammaln
rng=np.random.default_rng(20270109)
exact=[]
for N in range(2,6):
 ns=s.symbols('n:'+str(N));vec=s.Matrix(ns);nu=s.Rational(N,2)
 for d in range(1,N):
  for trial in range(2):
   while True:
    A=s.Matrix(rng.integers(-2,3,size=(N,d)).tolist())
    if A.rank()==d:break
   D=(A.T*A).det();Q=s.eye(N)-A*(A.T*A).inv()*A.T
   poly=(vec.T*Q*vec)[0]
   for p in [1,2,3]:
    co=s.Poly(s.expand(poly**p),*ns).terms();values=[]
    for j in range(5):
     sph=0;gauss=0
     for mon,c in co:
      ex=list(mon);ex[0]+=2*j
      if any(k%2 for k in ex):continue
      h=[k//2 for k in ex]
      val=s.prod(s.rf(s.Rational(1,2),k) for k in h)
      sph+=c*val/s.rf(nu,p+j)
      gauss+=c*2**(p+j)*val
     lhs=D**p*s.rf(nu+p,j)/s.rf(s.Rational(1,2),j)*sph
     rhs=D**p*gauss/(2**p*s.rf(nu,p)*2**j*s.rf(s.Rational(1,2),j))
     assert lhs==rhs;values.append(lhs)
    assert all(values[j+1]>=values[j] for j in range(4));exact.append([N,d,trial,p,[str(x) for x in values]])
print('Exact angular and tilted Gaussian identity/monotonic count:',len(exact)*5,'identities,',len(exact)*4,'increments',flush=True)
# Check actual arbitrary-b matrix Gram transform. Joint active residual A and W
# whitened with diagonal canonical cross in common active coordinates.
def central(N,d,p):
 j=(N-np.arange(d))/2
 return np.exp(d*p*np.log(2)+np.sum(gammaln(j+p)-gammaln(j)))
checks=[]
for N,d,l,p in [(2,1,2,.25),(3,2,2,.12),(3,2,3,.75),(4,2,3,.3),(4,3,2,1.2),(5,4,4,.31)]:
 seed=1000*N+10*d+l;g=np.random.default_rng(seed);cross=np.zeros((d,l));m=min(d,l);cross[:m,:m]=np.diag(g.uniform(.2,.94,m));u=g.normal(size=d)*.7;b=g.normal(size=l)*.7
 R=g.normal(size=(l,l));H=.18*(R.T@R)/l+.03*np.eye(l);x=1.1
 T=2*H@np.linalg.inv(np.eye(l)+2*H);V=np.eye(d)-cross@T@cross.T;P=np.linalg.det(V);y=(u-cross@T@b)@np.linalg.solve(V,u-cross@T@b)
 L=np.linalg.det(np.eye(l)+2*H)**(-N/2)*np.exp(-x*b@T@b/2);nu=N/2;star=central(N-1,d,p)
 # actual independent residual array E_a correlated with W by C. Draw W conditional on E_a.
 Lw=np.linalg.cholesky(np.eye(l)-cross.T@cross)
 exacts=[];samples=[]
 for j in [0,1,4,9]:
  wj=np.exp(gammaln(nu+p+j)-gammaln(nu+p)+gammaln(nu)-gammaln(nu+j));ref=wj*L*P**p*hyp1f1(-p,nu+j,-x*y/2);exacts.append(ref)
  reps=[]
  for k in range(5):
   data=qmc.Sobol(d=1+N*(d+l),scramble=True,seed=seed*10+k).random_base2(16)
   alpha=beta.ppf(data[:,0],(N-1)/2,j+.5);noise=norm.ppf(data[:,1:]).reshape((-1,N,d+l))
   A=noise[:,:,:d].copy();W=A@cross+noise[:,:,d:]@Lw.T
   A[:,0,:]+=np.sqrt(x*alpha)[:,None]*u
   W[:,0,:]+=np.sqrt(x*alpha)[:,None]*b;W[:,-1,:]+=np.sqrt(x*(1-alpha))[:,None]*b
   A=A[:,:-1,:];Gram=A.transpose(0,2,1)@A
   zeta=np.maximum(np.linalg.det(Gram),0)**p
   tr=np.einsum('bni,ij,bnj->b',W,H,W,optimize=True)
   reps.append(wj*np.mean(zeta*np.exp(-tr))/star)
  err=abs(np.mean(reps)-ref)/ref;samples.append(reps)
  print('matrix transform',N,d,l,p,j,'relative error',err,flush=True)
  checks.append(dict(N=N,d=d,l=l,p=p,j=j,b=b.tolist(),u=u.tolist(),H=H.tolist(),cross=cross.tolist(),ref=float(ref),reps=list(map(float,reps)),rel_err=float(err)))
 assert all(exacts[i+1]>=exacts[i] for i in range(3))
 # The transform is an integral against a nonnegative test, hence count order is expected.
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(exact=exact,transform_checks=checks,max_relative_error=max(x['rel_err'] for x in checks)),indent=2)+'\n')
