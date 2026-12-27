"""Audit of the one-unit-exponent wide-first theorem, independent formulas."""
import json, math
from fractions import Fraction as Q
import numpy as np
import mpmath as mp
from scipy.stats import qmc,norm
import sympy as sp
def rational():
    rng=np.random.default_rng(2026122704)
    cnt=0
    xvar=sp.Symbol('x')
    for _ in range(360):
        n=int(rng.integers(2,8));p=int(rng.integers(1,9))
        x=Q(int(rng.integers(0,100)),10);y=Q(int(rng.integers(0,100)),10)
        # PSD via rational Gram from two mean rows; choose x,y as squares.
        a=Q(int(rng.integers(-30,31)),10);b=Q(int(rng.integers(-30,31)),10)
        c=Q(int(rng.integers(-30,31)),10)
        x=a*a;y=b*b+c*c;z=a*b;rho=Q(int(rng.integers(-9,10)),10)
        al=Q(n,2)
        coeff=[]
        s=Q(1)
        for m in range(p+1):
            if m:s*=Q(p-m+1,m)/(2*(al+m-1))
            coeff.append(s)
        def ev(j):
            return sum(coeff[m]*math.prod(range(m-j+1,m+1))*x**(m-j) for m in range(j,p+1))
        M,M1,M2=map(ev,range(3))
        Fx=(n+2*rho*rho*(p-1)+y)*M1+(4*rho*z-2*rho*rho*x)*M2
        off=2*rho*M1
        assert Fx>0 and Fx*M-off*off>0
        cnt+=1
    return cnt
def fractional():
    mp.mp.dps=55
    rng=np.random.default_rng(2026122705); minimum=mp.inf; min_lower=mp.inf; max_ode=mp.mpf('0')
    for _ in range(240):
        n=int(rng.integers(2,8)); al=mp.mpf(n)/2
        p=mp.mpf(str(float(np.exp(rng.uniform(-6,3.0)))))
        x=mp.mpf(str(float(np.exp(rng.uniform(-10,8)))))
        rho=mp.mpf(str(float(rng.uniform(-.999,.999))))
        H=mp.hyp1f1(-p,al,-x/2)
        Hp=(p/(2*al))*mp.hyp1f1(1-p,al+1,-x/2)
        Hpp=(p*(p-1)/(4*al*(al+1)))*mp.hyp1f1(2-p,al+2,-x/2)
        ss=Hp/H; rr=Hpp/Hp
        ode=abs((2*x*Hpp+(n+x)*Hp-p*H)/H)
        max_ode=max(max_ode,ode)
        lower=n+2*rho*rho*(p-1)-2*rho*rho*x*rr-4*rho*rho*x*rr*rr-4*rho*rho*ss
        transformed=n*(1-rho*rho)+rho*rho*((n-2)*(1+2*ss)+2*x*(1+2*rr)*(ss-rr))
        assert abs(lower-transformed)<mp.mpf('1e-45')*(1+abs(lower))
        assert ss>=rr and rr>=-mp.mpf('.5') and lower>0
        minimum=min(minimum,ss-rr);min_lower=min(min_lower,lower)
    return dict(count=240,minimum_logconcavity_margin=str(minimum),minimum_PSD_lower=str(min_lower),max_ode_relative=str(max_ode))
def direct_cases():
    out=[]
    for n,p,rho,x,y,z in [(2,.1,.97,2.3,1.2,-1.5),(2,2.45,-.81,.09,5.,-.4),(2,1.6,.997,1.2,1.4,-1.25),(3,.6,.51,3.,2.,1.2)]:
        al=mp.mpf(n)/2; xx=mp.mpf(x)
        norm_const=2**p*float(mp.gamma(al+p)/mp.gamma(al))
        M=norm_const*float(mp.hyp1f1(-p,al,-xx/2))
        M1=norm_const*float(p/(2*al)*mp.hyp1f1(1-p,al+1,-xx/2))
        target=(n+2*rho*rho*p+y)*M+(4*rho*z-2*rho*rho*x)*M1
        vals=[]
        for seed in range(4):
            raw=norm.ppf(qmc.Sobol(2*n,scramble=True,seed=29271+seed).random_base2(17)).reshape(-1,n,2)
            B=raw[:,:,0].copy(); C=rho*B+np.sqrt(1-rho*rho)*raw[:,:,1]
            B[:,0]+=np.sqrt(x); C[:,0]+=z/np.sqrt(x);C[:,1]+=np.sqrt(y-z*z/x)
            vals.append(float(np.mean(np.sum(B*B,axis=1)**p*np.sum(C*C,axis=1))))
        err=abs(np.mean(vals)-target)/target
        assert err<.008
        out.append(dict(params=[n,p,rho,x,y,z],target=target,qmc=vals,error=err))
    return out
if __name__=='__main__':
    print(json.dumps(dict(exact=rational(),fractional=fractional(),direct=direct_cases()),indent=2))
