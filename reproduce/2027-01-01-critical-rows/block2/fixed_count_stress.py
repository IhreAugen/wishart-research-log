"""Test radial monotonicity of individual positive count components at the hard
adjacent rank. Does not assert an actual original mixture counterexample.
Uses the exact projected-row Beta representation, paired finite differences.
"""
import json, math
import numpy as np
from scipy.stats import qmc,norm,beta
from scipy.optimize import differential_evolution
from pathlib import Path

def draws(N,j,seed,power):
 M=N-1;arr=qmc.Sobol(d=1+M*M+N*M,scramble=True,seed=seed).random_base2(power)
 V=beta.ppf(arr[:,0],M/2,j+.5);z=norm.ppf(arr[:,1:]);E=z[:,:M*M].reshape((-1,M,M));F=z[:,M*M:].reshape((-1,N,M));return V,E,F

def params(x,M):
 p,q,la,lb=x[:4];u=np.exp(la)*np.array([1.] if M==1 else [np.cos(x[4]),np.sin(x[4])]);v=np.exp(lb)*np.array([x[4] if M==1 else np.cos(x[5]),0.] if False else [x[4]] if M==1 else [np.cos(x[5]),np.sin(x[5])]);ds=np.array(x[-M:]);rho=np.sqrt(1-np.exp(-ds));return p,q,u,v,rho

def evaluate(data,x,M,t):
 V,E,F=data;p,q,u,v,rho=params(x,M)
 B=E.copy();C=F.copy();C[:,:M,:]=rho*E+np.sqrt(1-rho*rho)*C[:,:M,:]
 B[:,0,:]+=t*np.sqrt(V)[:,None]*u
 C[:,0,:]+=t*np.sqrt(V)[:,None]*v;C[:,-1,:]+=t*np.sqrt(1-V)[:,None]*v
 if M==1:DA=B[:,0,0]**2;DC=np.sum(C[:,:,0]**2,axis=1)
 else:DA=np.linalg.det(B)**2;DC=np.maximum(np.linalg.det(np.swapaxes(C,-1,-2)@C),0)
 return DA**p*DC**q

def score(data,x,M,eps=.05):
 lo=evaluate(data,x,M,1-eps);hi=evaluate(data,x,M,1+eps);return (hi.mean()-lo.mean())/(eps*(hi.mean()+lo.mean()))
res=[]
for N,j in [(2,1),(2,4),(3,1),(3,4),(3,16)]:
 M=N-1;bounds=[(.02,.48),(.03,1.8),(-1,1.5),(-1,1.5)]+([(-1,1)] if M==1 else [(-np.pi,np.pi),(-np.pi,np.pi)])+[(1,8)]*M
 data=draws(N,j,30000+N*100+j,13)
 def fn(x):return score(data,x,M)/(x[0]+x[1])
 opt=differential_evolution(fn,bounds,seed=30200+N*100+j,popsize=8,maxiter=50,polish=False,tol=1e-7)
 print('discovery',N,j,score(data,opt.x,M),opt.x,flush=True)
 checks=[];small=[]
 for k in range(6):
  dd=draws(N,j,31000+N*100+j*10+k,18);checks.append(score(dd,opt.x,M,.05));small.append(score(dd,opt.x,M,.015))
 print('independent',N,j,checks,small,flush=True)
 res.append(dict(N=N,j=j,params=opt.x.tolist(),discovery=score(data,opt.x,M),confirmation=checks,smaller_eps=small,mean=float(np.mean(checks))))
 Path(__file__).with_suffix('.json').write_text(json.dumps(res,indent=2)+'\n')
