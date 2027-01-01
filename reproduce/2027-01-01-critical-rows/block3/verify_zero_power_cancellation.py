"""Uniform odd-kernel diagnostic and near-zero exponent derivative replays.
The positivity interval is analytic/nonquantified, not inferred from samples."""
from pathlib import Path
import json,math
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm,qmc
from scipy.special import gammaln

def calc(p,l,weight,with_z=False):
 def omega(z):
  return math.exp(-z*z/2)/math.sqrt(2*math.pi)*weight(z)*(z if with_z else 1)
 # local signed cancellation, paired difference is well behaved down to p=0
 def odd(t):return t**(2*p-1)*(omega(t-l)-omega(-t-l))
 local=quad(odd,0,1,epsabs=1e-10,limit=200)[0]
 far=quad(lambda y:(y+l)**(2*p-1)*omega(y),1-l,np.inf,epsabs=1e-10,limit=200)[0]-quad(lambda y:(-y-l)**(2*p-1)*omega(y),-np.inf,-1-l,epsabs=1e-10,limit=200)[0]
 return local+far

rows=[]
for p in [.2,.01,.0001,1e-7]:
 exact=math.exp(p*math.log(2)+gammaln(p+.5)-gammaln(.5));v=calc(p,0,lambda x:1,True);assert abs(exact-v)<1e-9
 for l in [0,1.,3.,10.,30.,100.]:
  # Includes nonsmooth weight at the singularity, polynomial growth elsewhere.
  f=lambda z: abs(z+l)**.13 + (1+(z-.3)**2)**.07
  v1=calc(p,l,f,False);v2=calc(p,l,f,True)
  rows.append([p,l,v1,v2])
print('odd kernel finite values',len(rows),'exact l=0 benchmarks pass; max |I|',max(abs(z) for r in rows for z in r[2:]),flush=True)

# For actual conditional determinant product, use stable paired finite differences
# in log amplitude rather than derivative of tiny determinant powers. Normalizing at
# the center of comparison, use expm1 of the log ratio to avoid cancellation.
def getdraw(N,ell,seed):
 z=norm.ppf(qmc.Sobol(d=N*(N+ell),scramble=True,seed=seed).random_base2(17)).reshape(-1,N,N+ell)
 return z[:,:,:N],z[:,:,N:]
def ld(A):
 _,R=np.linalg.qr(A,mode='reduced');d=np.abs(np.diagonal(R,axis1=-2,axis2=-1));return 2*np.sum(np.log(np.maximum(d,1e-300)),axis=-1)
def qlog(B,C,p,q,a,b,t):
 X=B.copy();Y=C.copy();X[:,0,0]+=a*t;Y[:,0,0]+=b*t
 # normalize by a at the comparison center, irrelevant to derivative sign
 if a>=1:X[:,0,:]/=a # row determinant scales exactly for square B
 if b>=1:
  # C nonsquare: normalize overall determinant separately; a,b center fixed
  return p*ld(X)+q*(ld(Y)-2*np.log(b))
 return p*ld(X)+q*ld(Y)
out=[]
for p in [1e-2,1e-5,1e-8]:
 for rho in [0.,.99999,1.]:
  N=3;ell=2;u,v=getdraw(N,ell,20270106);C=rho*u[:,:,:ell]+math.sqrt(1-rho*rho)*v
  for q in [.15,.9]:
   for label,b in [('unloaded',0.),('shrinking',p**.5*.04),('finite',.8),('divergent',40.)]:
    for a in [10.,200.,10000.]:
     eps=2e-4;hi=qlog(u,C,p,q,a,b,math.exp(eps));lo=qlog(u,C,p,q,a,b,math.exp(-eps));base=qlog(u,C,p,q,a,b,1.)
     # stable derivative t d/dt of the normalized expectation
     der=np.mean(np.exp(lo)*np.expm1(hi-lo))/(2*eps);val=np.mean(np.exp(base));r=der/(val*(p if label in ['unloaded','shrinking'] else 1))
     out.append(dict(p=p,q=q,rho=rho,label=label,a=a,b=b,scaled_derivative=float(r)))
   # concise progress
   vals=[x['scaled_derivative'] for x in out if x['p']==p and x['q']==q and x['rho']==rho and x['a']==10000.]
   print('p,q,rho',p,q,rho,'large a derivatives',vals,flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(kernel=rows,fractional=out),indent=2)+'\n')
