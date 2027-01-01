"""Independent real-power controls for all-scalar-first proof.
1. Laplace identities: deterministic Jacobi and adaptive quadrature.
2. Direct 2x2 Gaussian determinant QMC vs scalar-pair compound/Poisson/Beta
   mixture QMC, arbitrary noninteger q,h and correlated residuals.
These are numerical sanity checks only, not the proof.
"""
from pathlib import Path
import math,json
import numpy as np
from scipy.special import hyp1f1,roots_jacobi,gammaln
from scipy.integrate import quad
from scipy.stats import poisson,beta,gamma,norm,qmc

def f(nu,q,w):return hyp1f1(-q,nu,-w/2)
def L(nu,q,x,up,b,eta,s,v):
 alpha=2*s/(1+2*s);P=1-alpha*eta
 y=x*(up-alpha*b*np.sqrt(eta))**2/P
 return (1+2*s)**(-nu)*np.exp(-alpha*b*b*x/2)*P**q*f(nu,q,v*y)
def direct_LT(nu,q,x,up,Lperp,b,eta,s):
 alpha=2*s/(1+2*s);P=1-alpha*eta
 y=x*(up-alpha*b*np.sqrt(eta))**2/P+ x*Lperp
 return (1+2*s)**(-nu)*np.exp(-alpha*b*b*x/2)*P**q*f(nu,q,y)
def beta_quad(a,b,fun,nodes=96):
 if b==0:return fun(1.)
 z,w=roots_jacobi(nodes,b-1,a-1)
 return np.dot(w/np.sum(w),fun((z+1)/2))
def LT_mix(nu,q,x,up,Lperp,b,eta,s,nodes=96):
 z=x*Lperp/2
 jmax=int(poisson.ppf(1-1e-14,z))+8
 r=0.
 for j in range(jmax+1):
  # Original, un-tilted Beta mixture; finite Poisson tail only in numerical test.
  ratio=np.exp(gammaln(nu+j+q)-gammaln(nu+j)-gammaln(nu+q)+gammaln(nu))
  r+=poisson.pmf(j,z)*ratio*beta_quad(nu,j,lambda v:L(nu,q,x,up,b,eta,s,v),nodes)
 return r
def measure_diff(nu,q,x,up,b,eta,s,v1,v2):
 P=1-(2*s/(1+2*s))*eta
 direct=v1**(-q)*L(nu,q,x,up,b,eta,s,v1)-v2**(-q)*L(nu,q,x,up,b,eta,s,v2)
 integ=quad(lambda v:q*v**(-q-1)*P*L(nu,q-1,x,up,b,eta,s,v),v1,v2,epsabs=1e-10,epsrel=1e-10)[0]
 return direct,integ
def qmc_coords(seed,d,m):
 u=qmc.Sobol(d,scramble=True,seed=seed).random_base2(m)
 return np.clip(u,1e-12,1-1e-12)
def orig_samples(p,seed,m):
 q,h,x,up,uperp,b,rho,shift=p
 U=qmc_coords(seed,6,m);N=norm.ppf(U)
 B=N[:,:4].reshape(-1,2,2).copy()
 # cross covariance scalar with B first column (rho positive).
 Z=rho*B[:,:,0]+np.sqrt(1-rho*rho)*N[:,4:6]
 B[:,0,0]+=np.sqrt(x)*up;B[:,0,1]+=np.sqrt(x)*uperp
 Z[:,0]+=np.sqrt(x)*b
 det=B[:,0,0]*B[:,1,1]-B[:,0,1]*B[:,1,0]
 target=np.abs(det)**(2*q)*(shift+np.sum(Z*Z,axis=1))**h
 # central 2x2 determinant moment = E chi1^{2q}*E chi2^{2q}.
 K=2**(2*q)*np.exp(gammaln(.5+q)-gammaln(.5)+gammaln(1+q))
 return float(np.mean(target)/K)
def mix_samples(p,seed,m):
 q,h,x,up,uperp,b,rho,shift=p
 U=qmc_coords(seed,8,m)
 j=poisson.ppf(U[:,0],x*uperp**2/2).astype(int)
 v=np.ones(len(j));mask=j>0
 # Original Beta(a,j) and gamma-ratio weight, avoids high variance of v^-q.
 v[mask]=beta.ppf(U[mask,1],1,j[mask])
 N=norm.ppf(U[:,2:6])
 G=N[:,:2].copy();H=rho*N[:,:2]+np.sqrt(1-rho*rho)*N[:,2:4]
 G[:,0]+=np.sqrt(v*x)*up;H[:,0]+=np.sqrt(v*x)*b
 count=poisson.ppf(U[:,6],(1-v)*b*b*x/2).astype(int)
 extra=np.zeros(len(count));positive=count>0
 extra[positive]=gamma.ppf(U[positive,7],count[positive],scale=2.)
 ratio=np.exp(gammaln(1+j+q)-gammaln(1+j)-gammaln(1+q))
 return float(np.mean(ratio * np.sum(G*G,axis=1)**q * (shift+np.sum(H*H,axis=1)+extra)**h)/(2**q*np.exp(gammaln(1+q))))
def main():
 rng=np.random.default_rng(20261231)
 records=[]
 for q in [.03,.2,.45,.99,1.25,2.7,4.1]:
  for n in [2,3,6]:
   for _ in range(3):
    x=float(rng.uniform(.05,4));up=float(rng.uniform(-2,2));perp=float(rng.uniform(0,3));b=float(rng.uniform(-2,2));eta=float(rng.choice([.1,.6,.995]))
    s=float(rng.choice([0,.02,.3,2,10]));v1=float(rng.uniform(.03,.5));v2=float(rng.uniform(.6,1))
    a=direct_LT(n/2,q,x,up,perp,b,eta,s);bb=LT_mix(n/2,q,x,up,perp,b,eta,s)
    c,d=measure_diff(n/2,q,x,up,b,eta,s,v1,v2)
    assert abs(a-bb)<2e-10*max(1,abs(a)),(n,q,a,bb)
    assert c>=0 and abs(c-d)<5e-10*max(1,abs(c)),(n,q,c,d)
    records.append(dict(q=q,n=n,x=x,up=up,Lperp=perp,b=b,eta=eta,s=s,v1=v1,v2=v2,original_laplace=float(a),mixture_laplace=float(bb),measure_diff=float(c),positive_integral=float(d)))
 print(len(records),'Laplace/measure checks',flush=True)
 examples=[
  (.13,.37,.6,1.1,.8,-1.2,.92,0.),
  (.47,1.35,1.8,-.7,1.25,.6,.7,.3),
  (1.37,.61,1.2,.5,-1.1,-.3,.95,0.),
  (2.4,1.7,.8,-.8,.7,.9,.4,.2),
  (.72,2.32,2.1,1.3,.9,-.7,.8,0.),
  (1.8,.12,3.,.2,1.,.8,.97,.1),
 ]
 checks=[]
 for p in examples:
  a=np.array([orig_samples(p,1210+i,17) for i in range(8)])
  b=np.array([mix_samples(p,7780+i,17) for i in range(8)])
  err=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
  z=abs(a.mean()-b.mean())/max(err,1e-14)
  rel=abs(a.mean()-b.mean())/max(1,abs(a.mean()))
  assert rel<.025 and z<7,(p,a,b,z,rel)
  checks.append(dict(parameters=p,direct=a.tolist(),mixture=b.tolist(),absolute_error=float(abs(a.mean()-b.mean())),combined_scramble_SE=float(err),z_score=float(z),relative_difference=float(rel)))
  print(p[:3],z,rel,flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(laplace_checks=records,qmc_checks=checks,points_per_scramble=2**17,scrambles_per_route=8),indent=2)+'\n')
if __name__=='__main__':main()
