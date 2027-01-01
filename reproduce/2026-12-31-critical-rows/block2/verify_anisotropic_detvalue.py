"""Exact log-geometric derivative identity and independent raw vs
common-difference/compound representation for anisotropic two-row regression.
"""
import numpy as np
from scipy.stats import qmc,norm,poisson,gamma
import sympy as sp
import json
from pathlib import Path

def symbolic():
 u,a=sp.symbols('u a',positive=True)
 R=a*(u+u**(a-1))/(1+u**a)
 expected=a*((1-u**(2*a-2))+(a-1)*u**(a-2)*(1-u*u))/(1+u**a)**2
 assert sp.simplify(sp.diff(R,u)-expected)==0
 # complex-mode singular-value transform direct algebra in radii/relative phase
 A,B,x,y,c=sp.symbols('A B x y c')
 plus=A*A*x+B*B*y+2*A*B*c;minus=B*B*x+A*A*y+2*A*B*c
 assert sp.expand(plus-minus-(A*A-B*B)*(x-y))==0
 return str(expected)
def sample(p,g,seed,mode,m=17):
 lam1,lam2,q,h1,h2=p
 U=qmc.Sobol(13,scramble=True,seed=seed).random_base2(m)
 U=np.clip(U,1e-12,1-1e-12);n=len(U)
 small=-np.log(U[:,0])/2
 alpha=np.sqrt(small+g)*np.exp(2j*np.pi*U[:,1])
 beta=np.sqrt(small)*np.exp(2j*np.pi*U[:,2])
 # swap the fair orientation (the scalar loads need not respect orientation)
 swap=U[:,3]<.5
 av=np.where(swap,beta,alpha);bv=np.where(swap,alpha,beta)
 z1=av+bv;z2=-1j*(av-bv)
 # correlated scalar residuals, independent of B residuals
 N=norm.ppf(U[:,4:8]);H1=N[:,0]+1j*N[:,1];H2=.55*H1+np.sqrt(1-.55**2)*(N[:,2]+1j*N[:,3])
 Z1=.6*z1-.7*z2+H1;Z2=-.3*z1+.9*z2+H2
 K=(.2+np.abs(Z1)**2)**h1*(.1+np.abs(Z2)**2)**h2
 a=(lam1+lam2)/2;b=(lam1-lam2)/2
 B1=a*av+b*bv;B2=b*av+a*bv
 if mode==0:
  N=norm.ppf(U[:,8:12])/np.sqrt(2)
  val=np.abs(np.abs(B1+N[:,0]+1j*N[:,1])**2-np.abs(B2+N[:,2]+1j*N[:,3])**2)
 else:
  z=np.where(swap,B1,B2)
  # independent proper normal P,Q; reuse additional sobol coordinate via
  # split count/jump quantile? Need 2 extra independent coordinates: create
  # larger Sobol dimension below in caller instead.
  N=norm.ppf(U[:,8:12])/np.sqrt(2)
  P=N[:,0]+1j*N[:,1];Q=N[:,2]+1j*N[:,3]
  # jump CDF represented by noncentral chi-square zero-df compound;
  # use U12 for both count and conditional gamma via randomized substream.
  # better independent pseudorandom uniform for gamma quantile, seeded.
  cnt=poisson.ppf(U[:,12],lam1*lam2*g).astype(int)
  rg=np.random.default_rng(seed+55555);j=np.zeros(n);mask=cnt>0
  j[mask]=gamma.ppf(rg.uniform(1e-12,1-1e-12,mask.sum()),cnt[mask],scale=1)
  val=np.abs(2*np.real((P+np.sqrt(2)*z)*np.conj(Q))+j)
 return float(np.mean(val**(2*q)*K))
def main():
 proof=symbolic();rec=[]
 for p in [(1.25,.18,.6,.35,.8),(2.,.45,1.3,.6,.35),(1.4,0.,.5,1.2,.7)]:
  values=[]
  for g in [.1,.7,2.0]:
   a=np.array([sample(p,g,1020+i,0,16) for i in range(6)])
   b=np.array([sample(p,g,1550+i,1,16) for i in range(6)])
   se=np.sqrt(a.var(ddof=1)/6+b.var(ddof=1)/6);diff=abs(a.mean()-b.mean())
   assert diff<max(7*se,.035*max(1,a.mean())),(p,g,a,b,se)
   values.append(a.mean())
   rec.append(dict(p=p,g=g,direct=a.tolist(),decomposed=b.tolist(),absolute_difference=float(diff),estimated_SE=float(se)))
  assert values[0]<=values[1]<=values[2],(p,values)
  print(p,values,flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(log_geometric_second=proof,qmc=rec),indent=2)+'\n')
if __name__=='__main__':main()
