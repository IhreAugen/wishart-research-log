"""Diagnostic only: conditioning on a wide block, n=2, two scalar targets.
Search for failure of the Gram-monotonicity Hessian at rank-one mean Gram.
Scores are whitened-row Hessians, can be noisy. No theorem from this screen."""
import numpy as np,json
from scipy.stats import qmc,norm
from scipy.special import logsumexp
from scipy.optimize import differential_evolution
def sample(m,seed):
    u=qmc.Sobol(4,scramble=True,seed=seed).random_base2(m)
    return norm.ppf(u)
def matrix(p,q,u,v,rho,G):
    X,Y,S,T=G.T
    r=np.hypot(X+u,S)**2
    b=np.hypot(rho*X+np.sqrt(1-rho*rho)*Y+v,rho*S+np.sqrt(1-rho*rho)*T)**2
    logs=p*np.log(r)+q*np.log(b); wt=np.exp(logs-logsumexp(logs))
    Z=G[:,2:]
    return ((Z.T*wt)@Z-np.eye(2))/2
def search():
    G=sample(15,2026122705)
    rng=np.random.default_rng(2712226)
    rows=[]
    for _ in range(1600):
        p,q=np.exp(rng.uniform(-3.8,1.6,2))
        u,v=rng.normal(0,3.5,2)
        rho=1-10**rng.uniform(-3,-.04)
        h=matrix(p,q,u,v,rho,G)
        ev=np.linalg.eigvalsh(h)[0]
        rows.append([ev,p,q,u,v,rho])
    rows.sort()
    refined=[]
    for item in rows[:20]:
        _,p,q,u,v,rho=item
        mats=[matrix(p,q,u,v,rho,sample(18,seed+5612)) for seed in range(4)]
        ev=np.linalg.eigvalsh(np.mean(mats,axis=0))
        refined.append(dict(initial=item,eig=ev.tolist(),component_eigs=[np.linalg.eigvalsh(m).tolist() for m in mats]))
    print(json.dumps(dict(ncases=len(rows),refined=refined),indent=2))
if __name__=='__main__': search()
