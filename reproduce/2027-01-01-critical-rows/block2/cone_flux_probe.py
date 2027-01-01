"""Falsification of a tempting stronger deterministic sphere lemma for p<1/2.
G=positive shifted quadratic norm power, even and monotone in t. This is a proxy
conditional-on-E multiplier test, NOT a sampled original Wishart counterexample.
"""
import numpy as np,json,math
from scipy.special import hyp1f1
from scipy.optimize import differential_evolution
from pathlib import Path
# sphere in 2D and 3D. Product depends on s,t only; for 3D integrate unused coordinate.
def nodes(N,n):
 th=(np.arange(n)+.5)*2*np.pi/n
 if N==2:return np.cos(th),np.sin(th),np.full(n,1/n)
 zz,w=np.polynomial.legendre.leggauss(max(16,n//16));rr=np.sqrt(1-zz**2)
 return (rr[:,None]*np.cos(th)).ravel(),(rr[:,None]*np.sin(th)).ravel(),np.broadcast_to(w[:,None]/(2*n),(len(w),n)).ravel()
def f(params,N,n=256,stats=False):
 # r=2p, b0>=0, mu>=0, G shift A arbitrary along the same horizontal axis,
 # q>0, regularization >=0. All normalized so radius R=1.
 r,lb,lmu,A,lq,le=params; p=r/2;b0=np.exp(lb);mu=np.exp(lmu);q=np.exp(lq);ep=np.exp(le)
 s,t,w=nodes_cached.get((N,n),(None,None,None))
 if s is None:s,t,w=nodes(N,n);nodes_cached[N,n]=(s,t,w)
 B=b0+s;S=B*B+t*t;z=mu*mu*t*t/S
 h=hyp1f1(-p,.5,-z/2);hp=p*hyp1f1(1-p,1.5,-z/2)
 dS=2*(B*s+t*t);g=(s-A)**2+t*t+ep
 dlog=p*dS/S+(hp/h)*z*(2-dS/S)+2*q*((s-A)*s+t*t)/g
 logp=p*np.log(S)+np.log(h)+q*np.log(g);P=np.exp(logp-logp.max())*w
 out=np.sum(P*dlog)/np.sum(P)
 return float(out)
nodes_cached={};results=[]
bounds=[(.015,.98),(-3,3),(-3,5),(-5,5),(-4,3),(-12,0)]
for N in [2,3]:
 for restart in range(4):
  res=differential_evolution(lambda x:f(x,N),bounds,seed=20270101+restart+N*10,popsize=10,maxiter=60,tol=1e-7,polish=False,workers=1)
  higher=f(res.x,N,1024);highest=f(res.x,N,2048 if N==2 else 1536)
  rec=dict(N=N,restart=restart,x=res.x.tolist(),initial=float(res.fun),higher=higher,highest=highest,n_eval=res.nfev)
  print(rec,flush=True);results.append(rec)
Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=2)+'\n')
