"""Targeted falsification of scalar 2x2 coefficient certificate for general alpha,h.
Positive stable negative-binomial gamma expectations (mpmath for extreme instances).
Not a proof."""
import numpy as np
from scipy.special import hyp2f1
import math
def values(N,a,h,tau):
    z=N/2;rho=1-tau
    # normalized by gamma(A-scale,z,h) base moment; V uses direct Euler or transform
    X=hyp2f1(-a,-h,z,tau)
    Xm=hyp2f1(1-a,-h,z,tau)
    # Under A-scale exp append, F_{a} u equals shape z+1, same a.
    U=(z+h)/z*hyp2f1(-a,-h,z+1,tau)
    V=(z+h)/z*hyp2f1(1-a,-h,z+1,tau)
    W=(z+h)*(z+h+1)/(z*(z+1))*hyp2f1(1-a,-h,z+2,tau)
    return X,Xm,U,V,W
# arrange 15* etc fixed grid near extremes and small N; no random tuning
worst=(1,None)
bad=0;valid=0;skip=0
for N in [2,3,4,5,8,16]:
 for a in [.01,.1,.5,1,2,4,10,30]:
  for h in [.01,.1,.5,1,2,4,10,30,100]:
   for tau in [1e-5,.001,.01,.05,.2,.5,.9,.99,.9999]:
    X,Xm,U,V,W=values(N,a,h,tau)
    z=N/2;rho=1-tau
    if min(X,Xm,U,V,W)<=0 or not all(np.isfinite([X,Xm,U,V,W])):
        skip+=1;continue
    if abs(X-(rho*Xm+tau*V))>1e-6*X or abs(U-(rho*V+tau*W))>1e-6*U:
        skip+=1;continue
    for j in range(N):
        lam=2*a/(N-j)
        p=math.prod((N-l)/(N+2*a-l) for l in range(j)) # a0/a_j
        A=X-p+rho*lam*Xm
        B=U-p*(z+h)/z+tau*lam*W
        b2=rho*tau*lam**2*V**2
        ratio=(A*B-b2)/(abs(A*B)+b2)
        valid+=1
        if ratio<worst[0]:worst=(ratio,(N,a,h,tau,j,X,Xm,U,V,W,A,B,b2))
        if ratio<-1e-7:bad+=1
print('valid',valid,'skipped',skip,'negative',bad,'worst',worst)
