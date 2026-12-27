"""Independent checks of the rank-one Gaussian/Laplace reduction. Numerical checks, not proofs."""
import numpy as np
from scipy.special import hyp1f1, roots_genlaguerre, gammaln, gamma
from scipy.integrate import quad
from scipy.stats import qmc, norm
from fractions import Fraction as Q
import math, json

def hfunc(p,alpha,u):
    return hyp1f1(-p,alpha,-u)
def hprime(p,alpha,u):
    return (p/alpha)*hfunc(p-1,alpha+1,u)
def params(a,c,b,rho,s):
    v0=1-rho*rho
    L=1/(1+2*s)
    vs=v0+rho*rho*L
    beta=b*b*s*L
    d=b-rho*a
    beta2=d*d*s/(1+2*v0*s)
    h=(c*c+(a-rho*b+rho*b*L)**2/vs)/2
    A=(a*a+c*c)/2
    return L,v0,vs,beta,beta2,h,A
def central(p,alpha,v,s):
    return np.exp(p*np.log(v)-alpha*np.log1p(2*s))
def mnorm(n,k,p):
    return np.exp(k*p*np.log(2)+sum(gammaln((n-i)/2+p)-gammaln((n-i)/2) for i in range(k)))
def transform(n,p,a,c,b,rho,x,s):
    L,v0,vs,beta,beta2,h,A=params(a,c,b,rho,s)
    C=central(p,n/2,vs,s)
    H=hfunc(p,n/2,x*h)
    z=C*np.exp(-x*beta)
    return z*H,z*(h*hprime(p,n/2,x*h)-beta*H)
def polar(p,q,a,c,b,rho,x,nn=96,nt=512):
    # Independent angular/radial integral given W. x=t^2.
    v0=1-rho*rho
    d=b-rho*a
    t=np.sqrt(x)
    rad,weights=roots_genlaguerre(nn,p)
    rr=np.sqrt(2*rad)[:,None]
    co=np.cos(2*np.pi*(np.arange(nt)+.5)/nt)[None,:]
    ss=1-co**2
    z1=c*c*x*ss/2
    z2=(rho*rho*rr**2+d*d*x+2*rho*d*t*rr*co)/(2*v0)
    z2=np.maximum(0,z2)
    H1=hfunc(p,.5,z1)
    H2=hfunc(q,1,z2)
    w=np.exp(-a*a*x/2+a*t*rr*co)
    factors=w*H1*H2
    deriv=w*((-a*a/2+a*rr*co/(2*t))*H1*H2
             + hprime(p,.5,z1)*(c*c*ss/2)*H2
             + H1*hprime(q,1,z2)*(d*d+rho*d*rr*co/t)/(2*v0))
    const=(2**p)*(2**p*gamma(p+.5)/gamma(.5))*((2*v0)**q*gamma(q+1))
    return const*(weights@np.mean(factors,axis=1)),const*(weights@np.mean(deriv,axis=1))
def laplace_moment(p,q,a,c,b,rho,x):
    assert 0<q<1
    # Near s=0 use 1st derivative of transform, not cancellation. Tail s>exp(28) analytic leading term.
    U,D=transform(2,p,a,c,b,rho,x,0.)
    L,v0,v,beta,beta2,h,A=params(a,c,b,rho,0.)
    hs=(b-rho*a)**2-b*b # dh/ds at 0
    Cprime=-2*(1+p*rho*rho)
    H1=hprime(p,1,x*A)
    H2=(p*(p-1)/2)*hfunc(p-2,3,x*A)
    Us=(Cprime-x*b*b)*U+x*hs*H1
    Ds=(Cprime-x*b*b)*D + hs*H1+x*A*hs*H2-b*b*U
    low=-22.; high=32.
    def integrals(which):
        base,base_s=(U,Us) if which==0 else (D,Ds)
        def f(v):
            s=np.exp(v)
            if v < -16:
                return -base_s*np.exp((1-q)*v)
            return (base-transform(2,p,a,c,b,rho,x,s)[which])*np.exp(-q*v)
        val=quad(f,low,-16,epsabs=1e-10,epsrel=1e-9)[0]+quad(f,-16,0,epsabs=1e-9,epsrel=1e-9)[0]+quad(f,0,high,epsabs=1e-9,epsrel=1e-9)[0]
        return (val-base_s*np.exp((1-q)*low)/(1-q)+base*np.exp(-q*high)/q) * q/gamma(1-q)*mnorm(2,2,p)
    return np.array([integrals(0),integrals(1)])
def exact_checks():
    rng=np.random.default_rng(20261227)
    count=0
    for _ in range(400):
        a,c,b,rho,s=[Q(int(v),10) for v in rng.integers(-9,10,5)]
        s=abs(s); v0=1-rho*rho; L=1/(1+2*s); v=v0+rho*rho*L
        h=(c*c+(a-rho*b+rho*b*L)**2/v)/2
        d=b-rho*a; beta=b*b*s*L; beta2=d*d*s/(1+2*v0*s); A=(a*a+c*c)/2
        assert h==A-beta+beta2
        assert v>0 and h>=0
        lam=Q(int(rng.integers(0,11)),10)
        assert beta+lam*h==lam*A+(1-lam)*beta+lam*beta2
        # Gamma ratio inequality (integer g = (Y+offset)^q) via direct rational moments.
        r=Q(int(rng.integers(1,13)),3); y=Q(int(rng.integers(0,11)),4); q=int(rng.integers(1,9))
        def moment(j):
            ans=0
            for l in range(q+1):
                prod=Q(1)
                for z in range(l): prod*=r+j+z
                ans+=math.comb(q,l)*y**(q-l)*2**l*prod
            return ans
        m0,m1,m2=[moment(j) for j in range(3)]
        assert r*(m1*m1-m0*m2)<=m0*(m2-m1)
        count+=1
    return count
def main():
    exact=exact_checks()
    # Arbitrary residuals and opposing, noninherited, nonorthogonal loading. x=t^2.
    cases=[
      (.17,.23,-1.1,.8,1.2,.81,.6),(.42,.71,-.5,1.8,.9,.65,1.3),(.88,.19,1.4,.7,-1.7,.84,.75),
      (.23,.91,.12,.45,1.9,.9,1.5),(.91,.95,2.2,.63,.3,.52,.4),(.49,.51,-1.3,.06,2.1,.72,2.1),
      (.05,.06,.2,1.5,2.3,.6,.9),(.75,.7,.0,.2,1.1,.7,1.0),(.67,.36,1.2,.3,0,.87,1.7),
      (.7,.27,1.3,.8,1.7,.5,.8),(.31,.83,0,0,1.4,.74,.5),(.99,.11,-1.7,.9,.3,.6,1.6),
      (1.3,.4,-.6,.5,1.1,.67,.5),(2.7,.6,1.4,.8,-1.1,.8,.9)]
    rows=[]
    for p,q,a,c,b,rho,x in cases:
        l=laplace_moment(p,q,a,c,b,rho,x)
        po=np.array(polar(p,q,a,c,b,rho,x))
        po2=np.array(polar(p,q,a,c,b,rho,x,160,1024))
        rel=np.max(abs(l-po2)/np.maximum(abs(po2),1e-13))
        assert rel < 4e-5,(p,q,a,c,b,rho,x,l,po,po2,rel)
        if p<=1: assert l[1]>0
        rows.append(dict(p=p,q=q,a=a,c=c,b=b,rho=rho,x=x,laplace=l.tolist(),polar=po2.tolist(),relative_discrepancy=float(rel)))
    # Numerical transforms themselves against independent QMC Gaussian simulation (including extra rows).
    mc=[]
    for i,(n,k,p,a,c,b,rho,x,s) in enumerate([
      (2,2,.33,-.8,.4,1.1,.72,.7,.3),(2,2,1.4,1.4,.8,.7,.9,.5,.2),
      (3,3,.71,.8,1.1,1.2,.65,1.2,.5),(4,2,2.2,-1.2,.7,1.5,.6,.3,.1)]):
        target=transform(n,p,a,c,b,rho,x,s)[0]*mnorm(n,k,p)
        vals=[]
        for seed in range(4):
            raw=norm.ppf(qmc.Sobol(n*(k+1),scramble=True,seed=seed+123).random_base2(17)).reshape(-1,n,k+1)
            A=raw[:,:,:k].copy()
            B=rho*A[:,:,0]+np.sqrt(1-rho*rho)*raw[:,:,k]
            A[:,0,0]+=a*np.sqrt(x); A[:,0,1]+=c*np.sqrt(x)
            B[:,0]+=b*np.sqrt(x)
            gram=np.matmul(A.transpose(0,2,1),A)
            D=np.maximum(np.linalg.det(gram),0)
            val=np.mean(D**p*np.exp(-s*np.sum(B*B,axis=1)))
            vals.append(val)
        err=abs(np.mean(vals)-target)/target
        assert err<.006,(target,vals,err)
        mc.append(dict(n=n,k=k,p=p,a=a,c=c,b=b,rho=rho,x=x,s=s,transform=float(target),qmc=vals,relative_error=float(err)))
    out=dict(exact_rational_checks=exact,polar_laplace=rows,mc_transform=mc,max_relative_polar_laplace=max(r['relative_discrepancy'] for r in rows),max_relative_mc=max(r['relative_error'] for r in mc))
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
