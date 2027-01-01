import numpy as np
from scipy.special import hyp1f1
from scipy.integrate import cumulative_trapezoid
from itertools import product
for r in [.01,.1,.25,.5,.75,.95]:
 p=r/2
 for mu in [.05,.5,1,2,3,5,10,30,100,300]:
  T=np.r_[0,np.geomspace(1e-7,1e6,25000)];S=1+T*T;z=mu**2*T*T/S
  h=hyp1f1(-p,.5,-z/2);hp=p*hyp1f1(1-p,1.5,-z/2);hpp=p*(p-1)/3*hyp1f1(2-p,2.5,-z/2)
  J=S**p*h;L=1/S
  # derivatives via independent analytic angular Laplacian
  dl=-mu*mu*hp/h;ddl=mu**4*(hpp/h-(hp/h)**2);loglap=(4*L*(1-L)*ddl+(2-4*L)*dl)/S
  Jt=J*(r-2*L*dl)*T/S
  aval=J*loglap+Jt**2/J
  A=cumulative_trapezoid(aval,T,initial=0)
  neg=np.where(aval<0)[0]
  # For tail condition sufficient for g monotone: A(T)>=0, and
  # for each a<=T, A(T) - A(a)+2Jt(a)>=0. equivalent A(T)>=max_{a<=T}(A(a)-2Jt(a)).
  sufficient=A-np.maximum.accumulate(A-2*Jt)
  # Stronger condition can be false but doesn't refute g-variational bound.
  worst=min(sufficient)/max(J[0],abs(A).max())
  if min(A)<-1e-10 or worst<-1e-7:
   print(r,mu,'Amin',min(A),'Ainf',A[-1],'tailfail',worst,'negative a at',None if not len(neg) else T[neg[0]],flush=True)
