"""Falsify a possible induction through shared rows: f(x)/x^(p+q) for two-row
fully shared active residual, arbitrary p,q. Numerical diagnostic only."""
import numpy as np,json,math
from scipy.special import hyp1f1
from scipy.stats import qmc,norm
from scipy.optimize import differential_evolution
from pathlib import Path

def score(data,params):
 p,q,lu,lv,lc,sg=params;u=np.exp(lu);v=np.exp(lv)*sg;c=np.exp(lc);g,h=data.T
 A=(g+u)**2+h*h;B=(g+v)**2+h*h;z=c*c*h*h/A
 F=hyp1f1(-p,.5,-z/2);Fp=p*hyp1f1(1-p,1.5,-z/2);k=z*Fp/F
 val=A**p*B**q*F
 dl=(p-k)*u*(g+u)/A+k+q*v*(g+v)/B
 return (p+q)-(val*dl).mean()/val.mean()
res=[]
for restart in range(4):
 D=norm.ppf(qmc.Sobol(d=2,scramble=True,seed=4100+restart).random_base2(14));bounds=[(.01,.48),(.01,2),(-2,5),(-2,5),(-2,5),(-1,1)]
 opt=differential_evolution(lambda z:score(D,z),bounds,seed=4300+restart,popsize=8,maxiter=50,polish=False,tol=1e-7)
 print('d',restart,opt.fun,opt.x,flush=True)
 checks=[]
 for j in range(6):
  data=norm.ppf(qmc.Sobol(d=2,scramble=True,seed=4500+j).random_base2(20));checks.append(score(data,opt.x))
 print('c',checks,flush=True);res.append(dict(params=opt.x.tolist(),discovery=float(opt.fun),checks=checks,mean=float(np.mean(checks))))
 Path(__file__).with_suffix('.json').write_text(json.dumps(res,indent=2)+'\n')
