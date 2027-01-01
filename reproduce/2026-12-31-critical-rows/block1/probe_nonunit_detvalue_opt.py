"""Search actual determinant-value derivative; float candidates only."""
from probe_nonunit_detvalue import *
import numpy as np
from scipy.optimize import minimize_scalar,minimize
from math import isfinite
def score(P):
 # g positive: evaluate ratio derivative to absolute-coefficient polynomial.
 n=len(P)
 c=np.array([i*float(v) for i,v in enumerate(P) if i])
 if not np.all(np.isfinite(c)):return (1,0)
 logs=np.log(np.maximum(np.abs(c),1e-300))
 signs=np.sign(c)
 def f(logg):
  a=logs+np.arange(n-1)*logg
  v=np.exp(a-max(a));return float(np.dot(signs,v)/sum(v))
 # grid with adaptive roots of terms, plus broad base
 pp=[]
 for i in range(n-1):
  if c[i]<0:
   for j in range(n-1):
    if c[j]>0 and i!=j:pp.append((logs[j]-logs[i])/(i-j))
 xs=np.sort(np.array([-25.,25.]+list(np.linspace(-12,12,25))+pp))
 vals=[f(x) for x in xs];k=int(np.argmin(vals));best=(vals[k],xs[k])
 if k>0 and k+1<len(xs):
  res=minimize_scalar(f,bounds=(xs[k-1],xs[k+1]),method="bounded")
  if res.fun<best[0]:best=(res.fun,res.x)
 return best
def make(v,p,h):
 LL,a,b,z1=np.exp(v[:4])
 rho=1-np.exp(-max(v[4],0))
 if v[4]<0:rho=0.
 return [[LL,0,z1],[0,a,-b]],[[1,0,0],[0,1,rho],[0,rho,1]]
def scan():
 rng=np.random.default_rng(20261231)
 res=[];neg=[]
 for p,h,N in [(2,1,500),(2,2,300),(2,4,300),(3,1,300),(3,2,200),(4,1,200),(4,3,80)]:
  best=(1,None,0)
  for i in range(N):
   v=np.r_[rng.uniform(-5,5,4),rng.uniform(0.05,14)]
   if i%4==0:v[3]=-15.
   L,C=make(v,p,h)
   P=coefficient(L,C,p,h,exact=False)
   if min(P[1:])>=0:continue
   b=score(P)
   if b[0]<best[0]:best=(b[0],v,b[1])
  if best[1] is not None:
   def obj(v):
    L,C=make(v,p,h);return score(coefficient(L,C,p,h,exact=False))[0]
   opt=minimize(obj,best[1],method='Nelder-Mead',options=dict(maxiter=250,xatol=1e-6,fatol=1e-8))
   if opt.fun<best[0]:
    L,C=make(opt.x,p,h); b=score(coefficient(L,C,p,h,exact=False))
    best=(b[0],opt.x,b[1])
   rec=dict(p=p,h=h,score=float(best[0]),parameters=best[1].tolist(),logg=float(best[2]))
   res.append(rec)
   if best[0]<-1e-6:
    # recompute exact with rationalized finite model (includes actual g exp).
    L,C=make(best[1],p,h);L=[[F(float(v)).limit_denominator(10**7) for v in row] for row in L]
    C=[[F(float(v)).limit_denominator(10**7) for v in row] for row in C]
    g=F(float(np.exp(best[2]))).limit_denominator(10**7)
    if C[1][2]<1 and g>0:
     P=coefficient(L,C,p,h); d=derivative(P,g)
     neg.append(dict(p=p,h=h,L=[[str(a) for a in row] for row in L],C=[[str(a) for a in row] for row in C],g=str(g),deriv=str(d)))
   print(rec,flush=True)
 Path('probe_nonunit_detvalue_opt.json').write_text(json.dumps(dict(result=res,neg=neg),indent=2)+'\n')
if __name__=='__main__':scan()
