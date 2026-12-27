"""Deterministic exact-polynomial evaluation for integer powers n=2.
Uses the two real rows as a circular complex Gaussian row. Search is not proof."""
import numpy as np
from math import comb,factorial
from scipy.optimize import differential_evolution
import json
def coeffs(mu,nu,p,q,rho):
    ax=np.array([comb(p,i)*mu**(p-i) for i in range(p+1)],complex)
    by=np.array([comb(q,i)*rho**i*nu**(q-i) for i in range(q+1)],complex)
    return np.convolve(ax,by)
def f_grad(U,rho,p,q):
    r,y,z=U # U11, U22, U12
    mu=np.sqrt(r)
    nv=z/mu
    vv=np.sqrt(y-z*z/r)
    nu=nv+1j*vv
    F=0.;dm=0.;dr=0.;di=0.
    for m in range(q+1):
        w=comb(q,m)**2*(1-rho*rho)**m*2**m*factorial(m)
        if w==0: continue
        cq=q-m
        c=coeffs(mu,nu,p,cq,rho)
        dmu=np.pad(p*coeffs(mu,nu,p-1,cq,rho), (0,1))
        dnu=np.pad(cq*coeffs(mu,nu,p,cq-1,rho), (0,1)) if cq else np.zeros(len(c))
        wt=np.array([float(2**j*factorial(j)) for j in range(len(c))])
        F+=w*np.sum(wt*abs(c)**2)
        dm+=w*2*np.real(np.dot(np.conj(c)*wt,dmu))
        dr+=w*2*np.real(np.dot(np.conj(c)*wt,dnu))
        di+=w*2*np.real(np.dot(np.conj(c)*wt,1j*dnu))
    d1=(dm/mu-dr*z/(r*mu)+di*z*z/(r*r*vv))/2
    d2=di/(2*vv)
    dc=(dr/mu-di*z/(r*vv))/2
    M=np.array([[d1,dc],[dc,d2]])/F
    return F,M
rng=np.random.default_rng(271204)
best=[]
for _ in range(4500):
    p,q=rng.integers(1,11,2)
    r,y=np.exp(rng.uniform(-4,4,2));z=np.sqrt(r*y)*rng.uniform(-.999,.999)
    rho=rng.uniform(.1,1)
    F,M=f_grad((r,y,z),rho,int(p),int(q))
    e=np.linalg.eigvalsh(M)[0]
    best.append([e,int(p),int(q),r,y,z,rho])
best.sort()
print(json.dumps(dict(ncases=len(best),minima=best[:20]),indent=2))
