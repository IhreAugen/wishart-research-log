"""Targeted numerical falsification: the still-open N=3, widths (1,3,2), p<.5,
full cross rank and both active/inactive loads. Optimize a frozen discovery QMC
then independently replay all kept candidates. Negative discovery is not proof."""
import numpy as np, math,json
from scipy.special import hyp1f1
from scipy.stats import qmc,norm
from scipy.optimize import differential_evolution
from pathlib import Path

def draws(seed,power):
 z=norm.ppf(qmc.Sobol(d=12,scramble=True,seed=seed).random_base2(power)).reshape((-1,3,4));return z[:,:,:2],z[:,:,2:]
def load(params):
 p,q,la,lb,lc,ang1,ang2,d1,d2=params
 u=np.exp(la)*np.array([np.cos(ang1),np.sin(ang1)]);v=np.exp(lb)*np.array([np.cos(ang2),np.sin(ang2)]);c=np.exp(lc)
 rho=np.sqrt(1-np.exp(-np.array([d1,d2]))) # d>0, arbitrary positive signs canonicalized
 return p,q,u,v,c,rho

def moments(X,Y,params,t=1,derivative=True):
 p,q,u,v,c,rho=load(params);A=X.copy();C=rho*X+np.sqrt(1-rho*rho)*Y
 A[:,0,:]+=t*u;C[:,0,:]+=t*v
 a=np.cross(A[:,:,0],A[:,:,1]);f=np.cross(C[:,:,0],C[:,:,1]);DA=np.sum(a*a,axis=-1);DC=np.sum(f*f,axis=-1)
 z=c*c*t*t*a[:,0]**2/DA
 h=hyp1f1(-p,.5,-z/2);val=DA**p * DC**q * h
 if not derivative:return val
 hp=p*hyp1f1(1-p,1.5,-z/2);k=z*hp/h
 # cross-product derivative: e1 x (u1 col2-u2 col1).
 a_v=u[0]*A[:,:,1]-u[1]*A[:,:,0];f_v=v[0]*C[:,:,1]-v[1]*C[:,:,0]
 DAp=2*(a[:,2]*a_v[:,1]-a[:,1]*a_v[:,2]);DCp=2*(f[:,2]*f_v[:,1]-f[:,1]*f_v[:,2])
 dl=(p-k)*DAp/DA+2*k/t+q*DCp/DC
 return val,val*dl

def score(X,Y,x):
 f,g=moments(X,Y,x);return g.mean()/f.mean()
# prevent trivial tiny-loading solutions, use two constrained subsets with
# q<.5 both small vs q>=.5 and opposing norm order A>B.
base=[(.02,.48),(.02,.48),(-1,1.8),(-1,1.8),(-1,1.8),(-np.pi,np.pi),(-np.pi,np.pi),(1,8),(1,8)]
results=[]
for kind in ['small_both','opposite_norm_order']:
 bounds=base.copy()
 if kind=='opposite_norm_order':bounds[1]=(.51,2.0)
 for restart in range(3):
  X,Y=draws(20270101+restart,12)
  def ff(x):
   # denominator prevents minimizing just because p,q tiny. Penalize the already
   # resolved norm-order region p<q and A<=B when q>=.5.
   p,q,u,v,c,rho=load(x)
   if kind=='opposite_norm_order' and u@u+c*c<=v@v:return 10.+v@v-u@u-c*c
   return score(X,Y,x)/((p+q)*min(1,u@u+v@v+c*c))
  opt=differential_evolution(ff,bounds,seed=20270134+restart,popsize=7,maxiter=38,tol=1e-6,polish=False)
  params=opt.x;small=score(X,Y,params);print('discovery',kind,restart,small,params,flush=True)
  checks=[];diffs=[]
  for j in range(6):
   U,V=draws(20271100+100*restart+j,17)
   f,g=moments(U,V,params);checks.append(g.mean()/f.mean())
   # independent symmetric finite difference through function evaluations compare score
   eps=.002
   v0=moments(U,V,params,1-eps,False).mean();v1=moments(U,V,params,1+eps,False).mean();diffs.append((v1-v0)/(2*eps*f.mean()))
  print('confirmation',kind,restart,checks,diffs,flush=True)
  results.append(dict(kind=kind,restart=restart,params=params.tolist(),discovery=small,confirmation=checks,finite_difference=diffs,average=float(np.mean(checks)),std_error=float(np.std(checks,ddof=1)/np.sqrt(len(checks)))))
  Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=2)+'\n')
