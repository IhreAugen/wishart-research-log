import numpy as np
from scipy.special import hyp1f1,roots_genlaguerre
from scipy.special import logsumexp
import json
def score(p,a,c,b,rho,t,r,N=96,NR=48):
    v=1-rho*rho; w=a-rho*b; k=b*t
    theta=(np.arange(N)+.5)*2*np.pi/N
    ph=theta.copy()
    sin=np.sin(ph)[:,None]; ct=np.cos(theta)[None,:]
    sd=np.sin(ph[:,None]-theta[None,:])
    z=(w*t*sin+rho*r*sd)/np.sqrt(v)
    q=z*z/2
    hp=hyp1f1(-p,.5,-q); hpd=2*p*hyp1f1(1-p,1.5,-q)
    rad,weight=roots_genlaguerre(NR,p)
    logW=logsumexp(np.log(weight)[:,None]+(c*t*np.sqrt(2*rad))[:,None]*np.cos(ph)[None,:],axis=0)
    logW=logW-logW.max()
    expo=logW[:,None]+k*r*ct
    expo=expo-expo.max()
    ew=np.exp(expo)
    f=ew*hp
    der=ew*(k*ct*hp+hpd*z*(rho*sd/np.sqrt(v)))
    return np.sum(der)/np.sum(f)
if __name__=="__main__":
    rng=np.random.default_rng(261227)
    v=[]
    for idx in range(1500):
        p=10**rng.uniform(-1.8,.6)
        a,b=rng.uniform(-4,4,2); c=10**rng.uniform(-2,.7)
        rho=rng.uniform(.02,.98); t=10**rng.uniform(-.7,.45); r=10**rng.uniform(-.8,.85)
        sc=score(p,a,c,b,rho,t,r)
        if np.isfinite(sc):
            v.append([sc,p,a,c,b,rho,t,r])
    v.sort()
    best=[]
    for _,p,a,c,b,rho,t,r in v[:20]:
        best.append([score(p,a,c,b,rho,t,r,N=256,NR=96),p,a,c,b,rho,t,r])
    print(json.dumps(dict(nfinite=len(v),minima=best),indent=2))
