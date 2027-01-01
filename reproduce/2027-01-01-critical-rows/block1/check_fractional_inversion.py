"""Independent fractional moment sanity checks via direct reduced Gaussian rows.
These are finite randomized quasi-Monte Carlo checks, not sign certificates.
"""
import numpy as np
from scipy.special import ndtri,hyp1f1,gammaln
from scipy.stats import qmc
from math import prod
from pathlib import Path
import json
import mpmath as mp
def central(q):
    return np.exp(2*q*np.log(2)+gammaln(1.5+q)-gammaln(1.5)+gammaln(1+q))
def coefficients(q,rho,u,v):
    a,b=np.square(rho)
    u1,u2,u3=u;v1,v2=v
    A=u1*u1+u2*u2;z=u3*u3;r=b*v1*v1+a*v2*v2
    W=np.array([1,a+b,a*b]);L=np.array([1,1+r,r])
    U=np.array([A+1,b*(u1*u1+v1*v1)+a*(u2*u2+v2*v2)+2*rho[0]*u1*v1+2*rho[1]*u2*v2,2*rho[0]*b*u1*v1+2*rho[1]*a*u2*v2])
    K=(rho[1]*v1*u1+rho[0]*v2*u2)**2
    V=np.array([A,A+K,K])
    M=np.array([[1,2*q/3,q*(14*q+11)/15],[2*q/3,4*q*(q-1)/15,2*q*(q-1)*(2*q+1)/15],[q*(14*q+11)/15,2*q*(q-1)*(2*q+1)/15,q*(q-1)*(4*q*q-1)/30]])
    return [2*z*(W@M@W),2*z*(U@M@W+W@M@L)+z*z*(W@M@W),2*z*(V@M@W+U@M@L)+2*z*z*(W@M@L),2*z*(V@M@L)+z*z*(L@M@L)]
def formula(q,rho,u,v,x):
    d=coefficients(q,rho,u,v);gamma=q-2
    return sum(dj*(x/2)**j/prod(1.5+k for k in range(j))*hyp1f1(-gamma,1.5+j,-x/2) for j,dj in enumerate(d,1))
def direct(q,rho,u,v,x,seed,power=17):
    z=ndtri(qmc.Sobol(12,scramble=True,seed=seed).random_base2(power)).reshape(-1,3,4)
    B=z[:,:,:2].copy()
    C=B*np.array(rho)+z[:,:,2:]*np.sqrt(1-np.array(rho)**2)
    B[:,0,:]+=np.sqrt(x)*np.array(u[:2]);C[:,0,:]+=np.sqrt(x)*np.array(v)
    AB=np.sum(np.cross(B[:,:,0],B[:,:,1])**2,axis=1)
    CB=np.linalg.det(B[:,1:,:])**2
    AC=np.sum(np.cross(C[:,:,0],C[:,:,1])**2,axis=1)
    z=x*u[2]**2
    return np.mean((6*z*AB*CB+z*z*CB*CB)*AC**q)/(360*central(q))
def check_series():
    mp.mp.dps=60;mx=mp.mpf(0)
    for q0 in ['.05','.25','.5','.75','1','1.5','2','3.5','5','9','20','100']:
        q=mp.mpf(q0);nu=mp.mpf('1.5');h=q-mp.mpf('.5');gamma=q-2
        d=list(map(mp.mpf,['.75','-.25','.9','-.12']))
        for n in range(1,40):
            # Coefficient obtained from the original noncentral chi-square expansion
            def C(n):
                return sum(d[j-1]*mp.factorial(n)/mp.factorial(n-j)*mp.rf(nu+j+gamma,n-j)/(mp.rf(nu,j)*mp.rf(nu+j,n-j)) for j in range(1,min(4,n)+1))
            direct=C(n+1)-C(n)
            D=mp.rf(h+1,3)
            T=[h*D]+[mp.fac(n)/mp.fac(n-j)*mp.rf(h+j,4-j) if j<=n else mp.mpf(0) for j in range(1,5)]
            z=[(gamma+j)*T[j]+j*T[j-1] for j in range(1,5)]
            pred=mp.rf(h+1,n-1)/(mp.rf(nu,n)*(nu+n)*D)*sum(x*y for x,y in zip(d,z))
            err=abs(pred-direct)/max(mp.mpf(1),abs(direct)); mx=max(mx,err)
            assert err<mp.mpf('1e-50')
    return str(mx)
def main():
    ser=check_series();print("independent Poisson coefficient identity 468 cases, max relative error",ser,flush=True)
    fixtures=[]
    rng=np.random.default_rng(20270101)
    for q in [.1,.25,.5,.9,1.25,1.9,2.1,3.3,4.5]:
        for i in range(2):
            rho= rng.choice([.1,.4,.75,.95,.995],2)
            v=rng.normal(size=2);v/=np.linalg.norm(v)
            u=np.r_[rng.normal(size=2),rng.uniform(.4,1.5)]
            if i==0:u[:2]=-2*v
            x=rng.choice([.3,1.1,3,8])
            pred=formula(q,rho,u,v,x)
            vals=[direct(q,rho,u,v,x,200000+10*len(fixtures)+i) for i in range(6)]
            mean=float(np.mean(vals));se=float(np.std(vals,ddof=1)/np.sqrt(len(vals)))
            rel=(mean-pred)/pred
            row=dict(q=q,rho=rho.tolist(),u=u.tolist(),v=v.tolist(),x=float(x),analytic=float(pred),replicates=vals,mean=mean,se=se,relative_error=float(rel))
            fixtures.append(row);print(q,i,pred,mean,se,rel,flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(series_max_rel=ser,fixtures=fixtures),indent=2)+'\n')
    print("max abs relative (QMC only)",max(abs(f["relative_error"]) for f in fixtures))
if __name__=='__main__':main()
