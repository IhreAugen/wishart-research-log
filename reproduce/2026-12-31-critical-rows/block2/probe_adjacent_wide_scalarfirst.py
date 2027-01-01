"""Integer-power reconnaissance (1,3,2) at N=3 via canonical two-minor
polynomial and exact rank-one covariance moment polynomial. Floating fit only;
negative candidates require rational raw conditional replay.
"""
from verify_scalar_first_obstructions import determinant,power,mul
from functools import lru_cache
from math import prod
from collections import defaultdict
import numpy as np
from pathlib import Path
import json
import sympy as sp

@lru_cache(None)
def moment(t):
 # 4-var canonical covariance of 2+2, integer polynomial in rho1,rho2
 if not t:return {(0,0):1}
 if len(t)%2:return {}
 i=t[0];R=defaultdict(int)
 for j,k in enumerate(t[1:],1):
  if i==k:shift=(0,0)
  elif abs(i-k)==2:shift=(1,0) if min(i,k)==0 else (0,1)
  else:continue
  for (a,b),v in moment(t[1:j]+t[j+1:]).items():R[a+shift[0],b+shift[1]]+=v
 return {k:v for k,v in R.items() if v}
def cmul(P,Q):
 R=defaultdict(int)
 for (a,b),v in P.items():
  for (c,d),w in Q.items():R[a+c,b+d]+=v*w
 return R
@lru_cache(None)
def phi(n,p,q):
 # normalized determinant moment unaffected by inactive extra columns.
 H=mul(power(determinant(n,[0,1]),p,n),power(determinant(n,[2,3]),q,n))
 R=defaultdict(int)
 for key,co in H.items():
  P={(0,0):co}
  for t in key:P=cmul(P,moment(t))
  for k,v in P.items():R[k]+=v
 scale=prod((n-i+2*j) for i in range(2) for j in range(p))*prod((n-i+2*j) for i in range(2) for j in range(q))
 assert all(a%2==b%2==0 for (a,b),v in R.items() if v)
 return {(a//2,b//2):v/scale for (a,b),v in R.items() if v}
def polfit(C,v,p,q,ph):
 d=p+q;k=3
 # scale direction to unit norm for interpolation conditioning.
 vv=v/np.linalg.norm(v);C0=C[:k,:k];D0=C[k:,k:];X0=C[:k,k:]
 # polynomial in s, evaluate at Chebyshev extended range [0,3].
 ts=1.5+1.5*np.cos(np.pi*(2*np.arange(d+1)+1)/(2*(d+1)))
 yy=[]
 for t in ts:
  V=C0+t*np.outer(vv[:k],vv[:k]);W=D0+t*np.outer(vv[k:],vv[k:]);X=X0+t*np.outer(vv[:k],vv[k:])
  L=np.linalg.cholesky(V);R=np.linalg.cholesky(W);X=np.linalg.solve(L,X)@np.linalg.inv(R).T
  lamb=np.linalg.svd(X,compute_uv=False)**2
  f=sum(c*lamb[0]**a*lamb[1]**b for (a,b),c in ph.items())
  yy.append(np.linalg.det(V)**p*np.linalg.det(W)**q*f)
 return np.polynomial.polynomial.polyfit(ts,yy,d),vv
def main():
 rng=np.random.default_rng(20261231);out=[];neg=[]
 for p,q,nn in [(1,1,200),(2,1,500),(1,2,500),(2,2,800),(3,1,300),(1,3,300),(3,2,600),(2,3,600),(3,3,350)]:
  ph=phi(3,p,q);negc=0;mind=(1,None)
  for _ in range(nn):
   rank=int(rng.integers(1,6));L=rng.normal(size=(rank,5));M=L.T@L+np.eye(5)*10**rng.uniform(-5,1)
   T=np.zeros((5,5));T[:3,:3]=np.linalg.inv(np.linalg.cholesky(M[:3,:3]));T[3:,3:]=np.linalg.inv(np.linalg.cholesky(M[3:,3:]));C=T@M@T.T
   v=rng.normal(size=5)
   coeff,vv=polfit(C,v,p,q,ph)
   # normalized covariance-moment coeff -> conditional coeff via chi-square_N moments.
   raw=np.array([c/float(prod(3+2*i for i in range(j))) for j,c in enumerate(coeff)])
   if np.min(raw[1:])< -1e-8*max(abs(raw)):negc+=1
   gs=np.logspace(-3,3,80)
   D=np.polynomial.polynomial.polyval(gs,np.arange(1,len(raw))*raw[1:])
   A=np.polynomial.polynomial.polyval(gs,np.arange(1,len(raw))*abs(raw[1:]))
   rat=D/np.maximum(1e-100,A);mi=float(rat.min())
   if mi<mind[0]:mind=(mi,dict(C=C.tolist(),v=vv.tolist(),raw_coeff=raw.tolist(),x=float(gs[rat.argmin()])))
   if mi<-1e-6:neg.append(dict(p=p,q=q,score=mi,**mind[1]))
  out.append(dict(p=p,q=q,n=nn,negative_coeff=negc,score=mind[0],fixture=mind[1]))
  print(p,q,negc,mind[0],flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(results=out,negative=neg[:20]),indent=2)+'\n')
if __name__=='__main__':main()
