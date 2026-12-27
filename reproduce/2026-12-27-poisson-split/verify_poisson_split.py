"""Exact symbolic and independent numerical checks for scalar-first theorem.
The proof is in poisson_split_proof.md; tests do not replace it.
"""
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.special import gammaln, hyp1f1, betaincinv, gammaincinv
from scipy.stats import qmc, norm, poisson
from fractions import Fraction as Q
from verify_laplace import polar,mnorm
import math,json

def exact_integer():
    rng=np.random.default_rng(2026122702)
    def hi(p,alpha,z):
        val=Q(0); coeff=Q(1)
        for m in range(p+1):
            if m>0: coeff *= Q(p-m+1,m)/(alpha+m-1)
            val+=coeff*z**m
        return val
    counts=0
    for _ in range(200):
        p=int(rng.integers(1,10)); j=int(rng.integers(0,9)); al=Q(int(rng.integers(2,10)),2); z=Q(int(rng.integers(0,20)),7)
        w=Q(1)
        for m in range(j):w*=(al+p+m)/(al+m)
        w1=w*(al+p+j)/(al+j)
        assert w1*hi(p,al+j+1,z)-w*hi(p,al+j,z)== p*w/(al+j)*hi(p-1,al+j+1,z)
        counts+=1
    # Direct Gaussian polynomial Wick vs independent normalized transform derivative.
    ss=sp.Symbol("s"); V=sp.symbols("u0:6")
    polrows=[]
    for p,q,a,c,b,t in [(1,1,-3,sp.Rational(1,2),5,1),(2,2,1,2,-1,sp.Rational(1,2)),(1,3,-1,3,2,1),(3,1,2,-1,1,sp.Rational(3,2))]:
        rho=sp.Rational(3,5);sig=sp.Rational(4,5);v=sig**2
        a,c,b,t=map(sp.Rational,(a,c,b,t))
        X,Y,G,H,U,F=V
        det=(X+a*t)*H-Y*(G+c*t)
        B=(rho*X+sig*U+b*t)**2+(rho*Y+sig*F)**2
        poly=sp.Poly(sp.expand(det**(2*p)*B**q),V)
        def gm(k):
            if k%2:return 0
            return sp.factorial2(k-1) if k else 1
        wick=sum(co*math.prod(gm(k) for k in ex) for ex,co in poly.terms())
        L=1/(1+2*ss);vs=v+rho**2*L
        beta=b*b*ss*L
        ha=((a-rho*b+rho*b*L)**2/vs)/2
        z=t**2*(ha+c*c/2)
        h=sum(sp.binomial(p,i)*z**i/sp.factorial(i) for i in range(p+1))
        fac=sp.prod(2**p*sp.rf(sp.Rational(2-i,2),p) for i in range(2))
        T=fac*L*vs**p*sp.exp(-t*t*beta)*h
        exact=sp.simplify((-1)**q*sp.diff(T,ss,q).subs(ss,0))
        assert exact==wick,(p,q,exact,wick)
        polrows.append(dict(p=p,q=q,value=str(wick),monomials=len(poly.terms())))
    return counts,polrows

def hp(p,alpha,z): return mp.hyp1f1(-p,alpha,-z)
def exact_high_precision():
    mp.mp.dps=55
    rng=np.random.default_rng(2026122703); maxsplit=mp.mpf(0); maxdiff=mp.mpf(0); maxbeta=mp.mpf(0)
    for i in range(24):
        p=mp.mpf(str(float(rng.uniform(.05,3.7)))); al=mp.mpf(int(rng.integers(2,9)))/2
        za=mp.mpf(str(float(rng.uniform(0,12)))); zc=mp.mpf(str(float(rng.uniform(0,11))))
        j=int(rng.integers(0,10))
        def w(j):return mp.rf(al+p,j)/mp.rf(al,j)
        # Stop at 115 counts; Poisson mean<=11, neglected tail below the 55-digit working precision on this panel.
        terms=mp.fsum([mp.exp(-zc)*zc**m/mp.factorial(m)*w(m)*hp(p,al+m,za) for m in range(115)])
        d=abs(terms/hp(p,al,za+zc)-1); maxsplit=max(d,maxsplit)
        lhs=w(j+1)*hp(p,al+j+1,za)-w(j)*hp(p,al+j,za)
        rhs=p*w(j)/(al+j)*hp(p-1,al+j+1,za)
        maxdiff=max(maxdiff,abs(lhs/rhs-1))
        assert rhs>0
        if j:
            val=mp.quad(lambda u:u**(al-1)*(1-u)**(j-1)*hp(p,al,u*za),[0,.5,1])/mp.beta(al,j)
            maxbeta=max(maxbeta,abs(val/hp(p,al+j,za)-1))
    assert maxsplit<mp.mpf('1e-45') and maxdiff<mp.mpf('1e-45') and maxbeta<mp.mpf('1e-45')
    return dict(cases=24,max_poisson_split_relative=str(maxsplit),max_count_increment_relative=str(maxdiff),max_beta_relative=str(maxbeta))

def qmc_split(p,q,a,c,b,rho,x,jfixed=None,steps=17,scrambles=4):
    out=[]
    for seed in range(scrambles):
        u=qmc.Sobol(8,scramble=True,seed=20261227+seed).random_base2(steps)
        if jfixed is None:j=poisson.ppf(u[:,0],c*c*x/2).astype(int) if c else np.zeros(len(u),int)
        else:j=np.full(len(u),jfixed,dtype=int)
        U=np.ones(len(u)); mask=j>0
        U[mask]=betaincinv(1,j[mask],u[mask,1])
        W=norm.ppf(u[:,2:4]);E=norm.ppf(u[:,4:6])
        B=rho*W+np.sqrt(1-rho*rho)*E
        W[:,0]+=a*np.sqrt(U*x);B[:,0]+=b*np.sqrt(U*x)
        lam=b*b*(1-U)*x/2
        M=poisson.ppf(u[:,6],lam).astype(int)
        S=np.zeros(len(u)); mask2=M>0
        S[mask2]=2*gammaincinv(M[mask2],u[mask2,7])
        w=np.exp(gammaln(1+p+j)-gammaln(1+p)-gammaln(1+j))
        normalized=np.sum(W*W,axis=1)**p / np.exp(p*np.log(2)+gammaln(1+p))
        out.append(float(np.mean(w*normalized*(np.sum(B*B,axis=1)+S)**q)))
    return out

def main():
    ec,wick=exact_integer()
    hpresult=exact_high_precision()
    # Direct Gaussian angular integral versus *independent* count/Beta/CP distribution sampler.
    # Includes fractional wide >1 and opposing loads, previously not globally proved.
    cases=[(.17,.23,-1.1,.8,1.2,.81,.6),(.42,1.71,-.5,1.8,.9,.65,1.3),(1.88,.19,1.4,.7,-1.7,.84,.75),
           (1.23,2.31,-.12,1.45,1.9,.9,1.5),(2.11,1.95,2.2,.63,.3,.52,.4),
           (.49,2.51,-1.3,.76,2.1,.72,2.1),(3.25,.35,-.8,1.5,1.25,.6,.9),(.67,.36,1.2,.3,0,.87,1.7)]
    rows=[]
    for p,q,a,c,b,rho,x in cases:
        target=float(polar(p,q,a,c,b,rho,x,160,1024)[0]/mnorm(2,2,p))
        vals=qmc_split(p,q,a,c,b,rho,x)
        err=abs(np.mean(vals)-target)/target
        assert err<.009,(p,q,target,vals,err)
        rows.append(dict(p=p,q=q,a=a,c=c,b=b,rho=rho,x=x,target=target,mixture_values=vals,relative_error=float(err)))
    # Test finite measure monotonicity through powers on fixed-j independent mixtures.
    paths=[]
    for p,q,a,c,b,rho in [(.23,1.7,-1.2,.9,1.4,.75),(1.81,.31,-.6,.8,1.4,.85)]:
        vals=[[float(np.mean(qmc_split(p,q,a,c,b,rho,x,jfixed=j,steps=15,scrambles=2))) for x in [.15,.6,1.6]] for j in [0,1,2,4]]
        arr=np.array(vals); assert np.all(np.diff(arr,axis=0)>0) and np.all(np.diff(arr,axis=1)>0),arr
        paths.append(dict(p=p,q=q,a=a,b=b,rho=rho,x=[.15,.6,1.6],j=[0,1,2,4],moments=vals))
    print(json.dumps(dict(exact_count_checks=ec,exact_wick=wick,mpmath=hpresult,mixture=rows,paths=paths,max_relative_mixture_error=max(row['relative_error'] for row in rows)),indent=2))

if __name__=='__main__':main()
