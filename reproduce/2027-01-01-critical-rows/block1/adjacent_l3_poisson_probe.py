"""Targeted discovery check of l=3 extension, NOT a proof.
Uses central_squared_general exact central polynomial and the same Poisson
Schur reduction for wider width 4 exponent 2 and small width 3 any q>0.
"""
import numpy as np
import sympy as s
import ast,json
from pathlib import Path
from math import prod
q=s.symbols('q');records=json.loads(Path('central_squared_general.json').read_text())
r=records[-1];M=s.zeros(4)
for k,v in r['central_poly_basis'].items():
 i,j=ast.literal_eval(k);M[i,j]=M[j,i]=s.sympify(v)/ (2 if i!=j else 1)
MM=s.lambdify(q,M,"numpy")
def coeffs(N,p,n):
 gamma=p-2;h=N/2+gamma
 assert h>0
 T=[prod(n-j for j in range(i))/prod(h+j for j in range(i)) if n>=i else 0 for i in range(5)]
 return np.array([0]+[(gamma+j)*T[j]+j*T[j-1] for j in range(1,5)])
def Fcoef(a,inds):
 poly=np.array([1.])
 for i in inds:poly=np.convolve(poly,[1.,a[i]])
 return np.pad(poly,(0,4-len(poly)))
def zpoly(f):return np.r_[0.,f[:-1]]
def preprocess(a,weights):
 W=Fcoef(a,range(3))
 fs=np.array([Fcoef(a,[j for j in range(3) if j!=i]) for i in range(3)])
 zfs=np.array([zpoly(f) for f in fs]);cs=fs+zfs
 zs=np.zeros((3,3,4))
 for i in range(3):
  for j in range(i):
   f=Fcoef(a,[k for k in range(3) if k not in (i,j)])
   zs[i,j]=zs[j,i]=zpoly(f+zpoly(f))
 L=weights@cs
 return W,fs,zfs,cs,zs,L
def score(p,a,weights,n,MMat,prep):
 W,fs,zfs,cs,zs,L=prep
 m=MMat@W;l=MMat@L;z=coeffs(4,p,n)
 v1=z[2]*m+z[3]*l;v2=z[3]*m+z[4]*l
 k0=z[1]*W@m+z[2]*W@l
 g=fs@v1;h=zfs@v1;cc=cs@v2
 K=np.sqrt(a*weights)*h;c0=weights@g+k0
 D=np.diag(g+cc@weights)
 for i in range(3):
  for j in range(i):
   d=zs[i,j]@v2
   vv=np.zeros(3);vv[i]=-np.sqrt(a[i]*weights[j]);vv[j]=np.sqrt(a[j]*weights[i])
   D-=d*np.outer(vv,vv)
 quad=z[2]*W@m+2*z[3]*W@l+z[4]*L@l
 ev=np.linalg.eigvalsh(D).min()
 if np.max(abs(D))<1e-90:return np.nan,np.nan,np.nan
 if c0<=0 or ev<=0 or quad<0:return ev,quad,c0
 return ev,quad,(c0-K@np.linalg.solve(D,K))/c0
def main():
 rng=np.random.default_rng(20270101);out=[]
 for qv in [.05,.25,.5,.99,1.,1.5,2,3,4,5,8,10,20,50,100]:
  A=MM(qv);mn=(1e99,None);fail=0
  for i in range(400):
   ar=np.sort(rng.choice([0,.1,.4,.8,.95,.9999,1.],3))
   w=rng.dirichlet(np.ones(3)*(.15 if i%2 else 1))
   if i<20:ar=np.ones(3)
   prep=preprocess(ar,w)
   for n in [1,2,3,4,5,7,10,15,20,30,50,100,300]:
    ev,quad,g=score(qv,ar,w,n,A,prep)
    if not np.isfinite(g):continue
    if ev<=0 or quad<0 or g<0:fail+=1
    if g<mn[0]:mn=(g,dict(a=ar.tolist(),weights=w.tolist(),n=n,ev=ev,quad=quad))
  out.append(dict(q=qv,min_schur=mn[0],fixture=mn[1],negative=fail))
  print(out[-1],flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
