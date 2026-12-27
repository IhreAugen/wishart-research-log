# Independent targeted minimization of the radial score. Not proof.
from screen_radial import score
import numpy as np
from scipy.optimize import differential_evolution
import json

def fun(u,N=48):
    logp,a,logc,b,rho,logt,logr = u
    p=np.exp(logp); c=np.exp(logc); t=np.exp(logt); r=np.exp(logr)
    with np.errstate(over='ignore',invalid='ignore',divide='ignore'):
        s=score(p,a,c,b,rho,t,r,N,32)
    if not np.isfinite(s): return 1e4
    # Scale away trivial small rho/p/r: no changes of sign.
    return s/max(1e-7,r*(p*rho*rho+b*b*t*t))
reports=[]
for seed,sign in enumerate([-1,1]):
    bounds=[(-3.5,1.3),((-6,-.05) if sign<0 else (.05,6)),(-2.5,1.3),(.03,5),(.25,.96),(-1.1,1),(-1.1,1.7)]
    opt=differential_evolution(fun,bounds,seed=261227+seed,popsize=10,maxiter=90,tol=5e-5,polish=False,workers=1)
    logp,a,logc,b,rho,logt,logr=opt.x
    p,c,t,r=np.exp([logp,logc,logt,logr])
    refined=[]
    for N,NR in [(48,32),(128,64),(256,112),(512,176)]:
        refined.append([N,NR,float(score(p,a,c,b,rho,t,r,N,NR))])
    reports.append(dict(seed=seed,nfev=opt.nfev,objective=opt.fun,parameters=[float(v) for v in [p,a,c,b,rho,t,r]],refined=refined))
print(json.dumps(reports,indent=2))
