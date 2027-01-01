"""Resolve the endpoint under-resolution in the earlier independent small-x
quadrature by absorbing the Riesz endpoint powers analytically. Positive
integrands only. This diagnostic verifies constants, not the analytic proof."""
from pathlib import Path
import json,math
import numpy as np
from scipy.special import roots_jacobi,gammaln
from scipy.integrate import quad

def scaled(x,p,q,alpha,beta,n=128):
 s=p+q;assert s<1
 # lambda powers after r -> u/(x lambda(1-lambda)(alpha-beta)^2)
 nodes,weights=roots_jacobi(n,p-1,q-1);lam=(nodes+1)/2;weights=weights*2**(1-s)
 var=lam*(1-lam)*(alpha-beta)**2;mean2=(lam*alpha+(1-lam)*beta)**2
 pref=(p*alpha*(beta-alpha))**2*math.exp((2*s-2)*math.log(abs(alpha-beta))-gammaln(1-p)-gammaln(1-q))
 def integrand(logu):
  u=math.exp(logu);ratio=u/(x*var+2*u);z=u+x*ratio*mean2;small=z<1e-3;phi=np.empty_like(z)
  zs=z[small];phi[small]=.5-zs/3+zs**2/8-zs**3/30+zs**4/144
  zz=z[~small];phi[~small]=(-np.expm1(-zz)-zz*np.exp(-zz))/zz**2
  return math.exp((1-s)*logu)*np.dot(weights,ratio*phi)
 # at -infinity the envelope exp((1-s)*logu) integrable; sufficiently wide for s=.61 etc.
 low=min(math.log(x)-30,-45/(1-s));high=35
 ans,err=quad(integrand,low,high,epsrel=3e-10,epsabs=1e-12,limit=400)
 return pref*ans*x**s, pref*err*x**s

def asym(x,p,q,alpha,beta):
 s=p+q;A2=(p*alpha*(beta-alpha))**2
 logC=gammaln(p)+gammaln(q)+gammaln(1-s)-math.log(2)-gammaln(1-p)-gammaln(1-q)-gammaln(s)+2*(s-1)*math.log(abs(alpha-beta))
 return A2*math.exp(logC)*x**s/(s+1)
rec=[]
for p,q in [(.3,.25),(.49,.12),(.1,.02),(.43,.5)]:
 alpha=1.;beta=-p/q
 for x in [1e-2,1e-4,1e-6,1e-8,1e-10,1e-14]:
  v,e=scaled(x,p,q,alpha,beta,128);v2,e2=scaled(x,p,q,alpha,beta,256);ref=asym(x,p,q,alpha,beta)
  row=dict(p=p,q=q,x=x,scaled_low=v,scaled_high=v2,ratio=v2/ref,nested_relative_change=abs(v-v2)/v2,abs_quad_rel=e2/v2)
  print(p,q,x,'ratio',row['ratio'],'nested',row['nested_relative_change'],flush=True);rec.append(row)
Path(__file__).with_suffix('.json').write_text(json.dumps(rec,indent=2)+'\n')
