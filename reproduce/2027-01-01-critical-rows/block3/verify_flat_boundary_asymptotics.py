"""Positive independent quadrature of flat-boundary derivative + exact endpoint
quadratic checks. No numerical estimate is used to prove the asymptotic theorem."""
from pathlib import Path
import json,math
import numpy as np
from scipy.special import roots_jacobi,gamma,gammaln
from scipy.integrate import quad
import sympy as sp

p,q,u,v=sp.symbols('p q u v',positive=True)
ratio=p*q/(p+q)
assert sp.factor((p-ratio)*u*u+(q-ratio)*v*v+2*ratio*u*v-(p*u+q*v)**2/(p+q))==0
# General projection rank m>=3 endpoint strictly positive, because Gauss endpoint denom p+q+m/2-1.
a=sp.symbols('a',positive=True);r=p*q/(p+q+a-1)
assert sp.factor(p*q-(p+q)*r)==p*q*(a-1)/(p+q+a-1)

# Integral over lambda and log(r). The u-integral in (x f')'=A^2 x I(x)
# is computed exactly via phi(w). All quadrature integrands are nonnegative.
def derivative(x,p,q,alpha,beta,n=256):
 nodes,weights=roots_jacobi(n,-q,-p);lam=(nodes+1)/2;weights=weights*2**(p+q-1)
 var=lam*(1-lam)*(alpha-beta)**2;mean2=(lam*alpha+(1-lam)*beta)**2
 C=(p*alpha*(beta-alpha))**2*x*math.exp(-gammaln(1-p)-gammaln(1-q))
 def integrand(logr):
  r=math.exp(logr);D=r*var+r/(1+2*r)*mean2;w=x*D;phi=np.empty_like(w)
  small=w<1e-3
  ws=w[small];phi[small]=.5-ws/3+ws**2/8-ws**3/30+ws**4/144
  ww=w[~small];phi[~small]=(-np.expm1(-ww)-ww*np.exp(-ww))/ww**2
  return math.exp((2-p-q)*logr)/(1+2*r)*np.dot(weights,phi)
 end=max(35.,-math.log(x)+35.)
 val,err=quad(integrand,-40,end,epsabs=1e-11,epsrel=2e-10,limit=250)
 return C*val,C*err

def expected(x,p,q,alpha,beta):
 s=p+q;A2=(p*alpha*(beta-alpha))**2
 if abs(s-1)<1e-12:return A2*x*math.log(1/x)/4
 if s>1:return A2*2**(s-2)*gamma(s-1)*x/2
 logC=gammaln(p)+gammaln(q)+gammaln(1-s)-math.log(2)-gammaln(1-p)-gammaln(1-q)-gammaln(s)+2*(s-1)*math.log(abs(alpha-beta))
 return A2*math.exp(logC)*x**s/(s+1)
rec=[]
for p,q in [(.3,.25),(.49,.12),(.42,.58),(.75,.7)]:
 alpha=1.;beta=-p/q
 for x in [1e-2,1e-4,1e-6,1e-8,1e-10]:
  d,e=derivative(x,p,q,alpha,beta,256);d2,e2=derivative(x,p,q,alpha,beta,512);ref=expected(x,p,q,alpha,beta)
  rec.append(dict(p=p,q=q,x=x,d=d,d512=d2,asym=ref,ratio=d2/ref,reldiff=abs(d-d2)/d2));print(p,q,x,'ratio',d2/ref,'quad-diff',abs(d-d2)/d2,flush=True)
  assert d2>0
Path(__file__).with_suffix('.json').write_text(json.dumps(rec,indent=2)+'\n')
