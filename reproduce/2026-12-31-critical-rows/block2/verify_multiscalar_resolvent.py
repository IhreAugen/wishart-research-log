"""Exact resolvent positivity and obstruction; independent compound-path
simulation for multi-scalar rank-one wide target order.
Numerical simulation only verifies representation, not the proof.
"""
from fractions import Fraction as F
from itertools import permutations
from math import prod
import json
from pathlib import Path
import sympy as sp
import numpy as np
from scipy.special import gammaln
from scipy.stats import poisson, beta, qmc, norm

def path_exact():
 K=sp.Matrix([[3,-1,-sp.Rational(1,5)],[-1,3,-sp.Rational(1,2)],[-sp.Rational(1,5),-sp.Rational(1,2),2]])
 D=sp.diag(*[K[i,i] for i in range(3)]);W=D-K
 records=[]
 for d in [sp.Matrix([1,2,3]),sp.Matrix([0,1,2]),sp.Matrix([-1,-2,-1])]:
  for av in [[0,0,0],[sp.Rational(1,10),sp.Rational(3,4),2],[3,0,4]]:
   DA=D+2*sp.diag(*av);J=DA.inv()*W
   rho=max(sum(J[i,j] for j in range(3)) for i in range(3))
   assert 0<=rho<1
   u=DA.inv()*d;r=u;su=sp.Integer(0)
   for steps in range(60):
    value=(d.T*r)[0];assert value>=0;su+=value;r=J*r
   full=(d.T*(K+2*sp.diag(*av)).inv()*d)[0]
   ub=sum(abs(a) for a in d)*max(abs(a) for a in u)*rho**60/(1-rho)
   assert 0<=full-su<=ub
   records.append(dict(d=list(map(str,d)),A=list(map(str,av)),tail_bound=str(ub),actual_error=str(full-su)))
 # Mixed derivatives on shortest paths, exact sign adjusted.
 bad=[]
 for m in range(2,7):
  K=3*sp.eye(m)
  for i in range(m-1):K[i,i+1]=K[i+1,i]=-1
  d=sp.zeros(m,1);d[0]=1;d[m-1]=-1
  R=(K+200*sp.eye(m)).inv();v=R*d
  D=sp.Integer(0)
  for order in permutations(range(m)):
   D+=v[order[0]]*prod(R[i,j] for i,j in zip(order,order[1:]))*v[order[-1]]
  D*=2**m
  assert D<0
  bad.append(dict(path_vertices=m,sign_adjusted_derivative=str(D)))
 # Simple exact mixed second partial at A=0 for S=[[1,1/2],[1/2,1]].
 S=sp.Matrix([[1,sp.Rational(1,2)],[sp.Rational(1,2),1]])
 d=sp.Matrix([1,-1]);v=S*d;assert 8*v[0]*S[0,1]*v[1]==-1
 return records,bad

class PathJump:
 def __init__(self,K,d):
  self.K=K;self.D=np.diag(K);self.W=np.diag(self.D)-K;self.d=np.abs(d)
  h=np.linalg.solve(K,self.d);self.mass=float(self.d@h)
  self.start=self.d*h/self.mass
  self.trans=np.c_[self.W*h[None,:],self.d]/(self.D*h)[:,None]
  assert np.all(self.trans>=-1e-12) and np.allclose(self.trans.sum(1),1)
  self.cdf=np.cumsum(self.trans,axis=1);self.cdf[:,-1]=1.
 def compound(self,rate,rng):
  # rate: number of paths per sample (Poisson).
  n=len(rate);s=len(self.d);out=np.zeros((n,s))
  count=rng.poisson(rate);ids=np.repeat(np.arange(n),count)
  state=rng.choice(s,size=len(ids),p=self.start)
  steps=0
  while len(ids):
   steps+=1
   assert steps<10000
   hold=rng.exponential(2/self.D[state])
   np.add.at(out,(ids,state),hold)
   u=rng.random(len(ids))
   nx=np.sum(u[:,None]>self.cdf[state],axis=1)
   valid=nx<s
   ids=ids[valid];state=nx[valid]
  return out,steps
def simulate(p,seed,mixture):
 q,hs,x,up,uperp,shift=p
 K=np.array([[3.,-1.,-.2],[-1.,3.,-.5],[-.2,-.5,2.]])
 S=np.linalg.inv(K);dc=np.array([1.,2.,.5]);dc*=np.sqrt(.68/(dc@S@dc))
 c=S@dc;db=-np.array([1.2,.8,.7]);b=S@db
 C=S-np.outer(c,c);chol=np.linalg.cholesky(C)
 rng=np.random.default_rng(seed);m=130000
 if mixture:
  j=rng.poisson(x*uperp**2/2,size=m);v=np.ones(m);mask=j>0
  v[mask]=rng.beta(1.,j[mask])
  G=rng.normal(size=(m,2));H=G[:,:,None]*c+ rng.normal(size=(m,2,3))@chol.T
  G[:,0]+=np.sqrt(v*x)*up;H[:,0,:]+=np.sqrt(v*x)[:,None]*b
  jumps=PathJump(K,db);J,steps=jumps.compound((1-v)*x*jumps.mass/2,rng)
  ratio=np.exp(gammaln(1+j+q)-gammaln(1+j)-gammaln(1+q))
  W=np.sum(G*G,axis=1)**q*ratio/(2**q*np.exp(gammaln(1+q)))
  norms=np.sum(H*H,axis=1)+J
 else:
  B=rng.normal(size=(m,2,2));H=B[:,:,0,None]*c+rng.normal(size=(m,2,3))@chol.T
  B[:,0,0]+=np.sqrt(x)*up;B[:,0,1]+=np.sqrt(x)*uperp;H[:,0,:]+=np.sqrt(x)*b
  D=np.abs(B[:,0,0]*B[:,1,1]-B[:,0,1]*B[:,1,0])
  Kq=2**(2*q)*np.exp(gammaln(.5+q)-gammaln(.5)+gammaln(1+q))
  W=D**(2*q)/Kq;norms=np.sum(H*H,axis=1)
 a=W*np.prod((norms+np.array(shift))**np.array(hs),axis=1)
 return float(a.mean()),float(a.var(ddof=1)/len(a))
def main():
 rec,bad=path_exact();print(len(rec),'path replays',len(bad),'negative sign-adjusted derivatives',flush=True)
 ex=[(.31,[.63,1.25,.21],1.3,-.7,1.,[.2,0.,.1]),(1.35,[.45,.27,.85],.7,.5,.8,[0.,.1,0.])]
 out=[]
 for p in ex:
  a=[simulate(p,444+i,False) for i in range(8)]
  b=[simulate(p,554+i,True) for i in range(8)]
  am=np.mean([v[0] for v in a]);bm=np.mean([v[0] for v in b]);se=np.sqrt((sum(v[1] for v in a)+sum(v[1] for v in b))/64)
  assert abs(am-bm)<5*se,(p,am,bm,se)
  out.append(dict(parameters=p,direct=a,mixture=b,difference=float(am-bm),combined_mc_se=float(se),z_score=float((am-bm)/se)))
  print(p,am,bm,se,(am-bm)/se,flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(path_exact=rec,negative_mixed=bad,multiscalar_mc=out),indent=2)+'\n')
if __name__=='__main__':main()
