"""Two-row angular theorem regression and bounded full-load falsification screen.
Floating point checks only; no inference of all-SPD monotonicity.
"""
import json, numpy as np, mpmath as mp
from scipy.special import roots_genlaguerre, hyp1f1, gammaln, gamma, ndtri
from scipy.stats import qmc

def hg(a,b,x):
    # Large-negative-argument asymptotic after an observed scipy overflow;
    # checked against 60-digit mpmath on fixed fixtures below.
    x=np.asarray(x,dtype=float); r=np.empty_like(x); small=x<80
    r[small]=hyp1f1(a,b,-x[small])
    z=x[~small]; v=np.ones_like(z); term=np.ones_like(z)
    for k in range(1,17):
        term=term*(a+k-1)*(a-b+k)/(k*z); v+=term
    r[~small]=np.exp(gammaln(b)-gammaln(b-a)-a*np.log(z))*v
    assert np.isfinite(r).all() and (r>0).all()
    return r

def angular_radial(p,q,rho,a,c,b,t,nr=64,nt=128):
    # Conditional residuals V=G1+ta e, G=G2+tc e;
    # B=rho*G1 + sqrt(1-rho^2)*E + tb e. Integrate G2,E then polar V.
    sig2=1-rho*rho
    x,w=roots_genlaguerre(nr,p); r=np.sqrt(2*x[:,None])
    th=2*np.pi*np.arange(nt)[None,:]/nt; z=np.cos(th); sn2=np.sin(th)**2
    d=b-rho*a; u=t*t*c*c*sn2/2
    v=((rho*r*z+t*d)**2+(rho*r)**2*sn2)/(2*sig2)
    m=hg(-p,.5,u); mt=2*p*hg(1-p,1.5,u)*t*c*c*sn2
    h=hg(-q,1,v); ht=q*hg(1-q,2,v)*d*(rho*r*z+t*d)/sig2
    ex=np.exp(a*t*r*z-(a*t)**2/2)
    m0=w[:,None]*ex*m*h
    der=w[:,None]*ex*((a*r*z-a*a*t)*m*h+mt*h+m*ht)
    scale=2**p*(2**p*gamma(p+.5)/gamma(.5))*(2*sig2)**q*gamma(q+1)
    return float(scale*np.sum(m0)/nt),float(np.sum(der)/np.sum(m0))

def fixed_r(p,q,tc,R,u,sig,nt=4096):
    # derivative wrt narrow displacement u, tc is held fixed
    x=np.abs(np.cos(2*np.pi*np.arange(nt)/nt)); w=hg(-p,.5,(tc**2)*(1-x*x)/2)
    plus=((R+u)**2-2*R*u*(1-x))/(2*sig*sig)
    minus=((R-u)**2+2*R*u*(1-x))/(2*sig*sig)
    phip=hg(1-q,2,plus); phim=hg(1-q,2,minus)
    der=q/(2*sig*sig)*((u+R*x)*phip+(u-R*x)*phim)
    # average of two signs; only the positive constant is omitted
    idx=np.argsort(x); ordered=der[idx]
    if q<1:
        neg=np.flatnonzero(ordered<0); pos=np.flatnonzero(ordered>1e-14)
        assert len(neg)==0 or len(pos)==0 or neg.min()>=pos.max()
    return float(der.mean()),float((der*w).mean()),float(ordered[-1])

def raw(p,q,rho,a,c,b,t,seed,m=17):
    z=ndtri(qmc.Sobol(6,scramble=True,seed=seed).random_base2(m)).reshape(-1,2,3)
    V=z[:,:,0].copy(); V[:,0]+=t*a
    G=z[:,:,1].copy(); G[:,0]+=t*c
    B=rho*z[:,:,0]+np.sqrt(1-rho*rho)*z[:,:,2]; B[:,0]+=t*b
    D=(V[:,0]*G[:,1]-V[:,1]*G[:,0])**2
    return np.mean(D**p*np.sum(B*B,axis=1)**q)

if __name__=='__main__':
    mp.mp.dps=60; maxerr=0.
    for p0 in [.02,.17,.9,1.1,2.9,3.2]:
        for a0,b0 in [(-p0,.5),(1-p0,1.5),(-p0,1),(1-p0,2)]:
            xs=np.array([79.9,80.,100.,1000.,1e5])
            ref=np.array([float(mp.hyp1f1(a0,b0,-x)) for x in xs])
            maxerr=max(maxerr,np.max(np.abs(hg(a0,b0,xs)/ref-1)))
    assert maxerr<5e-10; print('special-function audit',maxerr,flush=True)
    # exact earlier Wick negative-control fixture for lost narrow noise after tilt
    for t in [0.,1.,2.,3.]:
        val,sl=angular_radial(1,1,1/np.sqrt(2),1.,3.,np.sqrt(2),t,96,256)
        assert abs(val-(12+74*t*t+40*t**4)/2)<1e-9
    print('PASS previous exact Wick 4 cases',flush=True)
    # A single-direction derivative need not be positive: this is why averaging
    # with an angular weight (and its ordering) matters.
    f=fixed_r(.21,.15,1.2,2.,.5,.025)
    print('parallel negative-control, avg and weighted avg', f,flush=True)
    assert f[2]<0 and f[0]>0 and f[1]>0
    nc=0; minimum=1e100
    for p in [.07,.31,1.6]:
        for q in [.08,.29,.78,1.,1.5]:
            for R in [.2,1.,3.]:
                for u in [.04,.4,1.8,5.]:
                    for sig in [.06,.7]:
                        a,b,z=fixed_r(p,q,1.4,R,u,sig,nt=1024)
                        assert a>=-1e-12 and b>=-1e-12,(p,q,R,u,sig,a,b)
                        nc+=1; minimum=min(minimum,a,b)
    print('PASS fixed radius sign/weight fixtures',nc,'min average',minimum,flush=True)
    # All-positive powers, full cross rank and independent loaded column,
    # with both target blocks loaded: compare raw 6D QMC.
    fixtures=[(.21,.34,.82,0.,.9,-.7),(.79,1.46,.95,0.,.55,.8),(1.33,.19,.7,0.,.9,.4)]
    vals=[]
    for j,args in enumerate(fixtures):
        for t in [.25,1.,3.]:
            val,sl=angular_radial(*args,t,112,320)
            coarse,_=angular_radial(*args,t,64,128)
            rv=np.array([raw(*args,t,s) for s in (891,892,893,894)])
            diff=abs(rv.mean()-val)/val
            print('angular',j,t,'F',val,'log derivative',sl,'grid diff',abs(coarse-val)/val,'qmc diff',diff,flush=True)
            assert sl>0 and abs(coarse-val)/val<2e-4 and diff<.01
            vals.append([j,t,val,sl,diff])
    # Negative control for attempting to prove pointwise monotonicity in variance:
    # small power of |N(mean,variance)| may decrease as variance grows.
    mp.mp.dps=60
    def abs_moment(p,sd,m):
        return sd**(2*p)*2**p*mp.gamma(p+.5)/mp.sqrt(mp.pi)*mp.hyp1f1(-p,.5,-m*m/(2*sd*sd))
    v1=abs_moment(.2,1.,5.);v2=abs_moment(.2,1.1,5.)
    print('variance countercheck',mp.nstr(v1,20),mp.nstr(v2,20),flush=True); assert v2<v1
    rng=np.random.default_rng(221226); screen=[]
    for i in range(360):
        p,q=10**rng.uniform(-1.7,.5,2);rho=1-10**rng.uniform(-3,0)
        a,c,b=rng.normal(size=3);a,c,b=np.array([a,c,b])/np.linalg.norm([a,c,b])
        t=10**rng.uniform(-1.2,.9)
        F,g=angular_radial(p,q,rho,a,c,b,t)
        screen.append([g,p,q,rho,a,c,b,t,F])
    screen.sort(); refined=[]
    for row in screen[:12]:
        g,p,q,rho,a,c,b,t,F=row
        f,g2=angular_radial(p,q,rho,a,c,b,t,112,384)
        refined.append([g,g2,abs(f-F)/f])
    print('general screen min',screen[0][0],'refined min',min(x[1] for x in refined),'max refinement score difference',max(abs(x[0]-x[1]) for x in refined),flush=True)
    assert all(np.isfinite(row).all() for row in screen)
    json.dump({'special_function_max_rel':float(maxerr),'negative_parallel_fixture':list(fixed_r(.21,.15,1.2,2.,.5,.025)), 'fixed_radius_checks':nc,'angular_qmc':vals,'variance_countercheck':[str(v1),str(v2)],'screen':screen,'refined':refined},open('angular_replay_results.json','w'),indent=2)
    print('PASS angular fixtures and bounded screen; screen not a proof',flush=True)
