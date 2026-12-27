"""Second-block audit. Independent conditioning/normalization and Poisson-mixture replay.
Original target SPD covariance reconstructed without using previous normal-form code."""
import json, math
import numpy as np
import scipy.special as sc
from scipy.stats import qmc, norm, poisson
from scipy.linalg import cholesky
from scipy.optimize import Bounds
from fractions import Fraction as Fr
import sympy as sp

def dp_norm(n,k,p):
    return np.exp(sum(p*np.log(2)+sc.gammaln((n-i)/2+p)-sc.gammaln((n-i)/2) for i in range(k)))

def make_case(n,k,rho,a,c,b,cond,seed,zvar,p,q,x):
    rng=np.random.default_rng(seed)
    # wide residual and regression direction in a rotated, non-diagonal basis
    basis=np.linalg.qr(rng.normal(size=(k,k)))[0]
    C=basis @ np.diag(np.geomspace(1,cond,k)) @ basis.T
    V=np.eye(k+1)
    V[0,-1]=V[-1,0]=rho
    trans=np.eye(k+1);trans[:k,:k]=C;trans[-1,-1]=1.2+rng.random()
    R=trans.T@V@trans
    l=np.zeros(k+1);l[:2]=[a,c];l[-1]=b
    l=l@trans
    # an actual centered SPD joint covariance (conditioning scalar last)
    Sigma=np.empty((k+2,k+2)); Sigma[:-1,:-1]=R+zvar*np.outer(l,l); Sigma[:-1,-1]=zvar*l
    Sigma[-1,:-1]=zvar*l; Sigma[-1,-1]=zvar
    # rederive residual entirely from actual covariance; check conditioning reduction
    l2=Sigma[:-1,-1]/Sigma[-1,-1]
    R2=Sigma[:-1,:-1]- np.outer(Sigma[:-1,-1],Sigma[-1,:-1])/Sigma[-1,-1]
    assert np.linalg.eigvalsh(Sigma)[0]>0
    assert np.allclose(R,R2)
    eig,vec=np.linalg.eigh(R2[:k,:k]); W=vec@np.diag(eig**-.5)@vec.T
    mu=l2[:k]@W; bs=l2[-1]/np.sqrt(R2[-1,-1])
    cr=W@R2[:k,-1]/np.sqrt(R2[-1,-1]); r=np.linalg.norm(cr)
    a2=(mu@cr)/r if r>1e-12 else mu[0]
    c2=np.sqrt(max(0.,mu@mu-a2*a2))
    assert np.max(abs(np.array([a2,c2,bs,r])-np.array([a,c,b,rho])))<1e-6
    unit=rng.normal(size=n);unit/=np.linalg.norm(unit)
    return dict(n=n,k=k,p=p,q=q,x=x,Sigma=Sigma,R=R2,l=l2,e=unit,abc_rho=(a2,c2,bs,r))

def direct(case,seed,m):
    n,k,p,q,x=[case[t] for t in ('n','k','p','q','x')]
    R=case['R'];l=case['l'];e=case['e']
    u=qmc.Sobol(n*(k+1),scramble=True,seed=seed).random_base2(m)
    g=norm.ppf(u).reshape(-1,n,k+1)@cholesky(R,lower=True).T
    g+=np.sqrt(x)*e[None,:,None]*l[None,None,:]
    A=g[:,:,:k]; B=g[:,:,-1]
    if n==k:
        ld=2*np.linalg.slogdet(A)[1]
    else:
        ld=2*np.sum(np.log(np.linalg.svd(A,compute_uv=False)),axis=1)
    vals=np.exp(p*(ld-np.linalg.slogdet(R[:k,:k])[1]))*(np.sum(B*B,axis=1)/R[-1,-1])**q/dp_norm(n,k,p)
    return np.mean(vals)

def sample_cp(b,t,u1,u2):
    nn=poisson.ppf(u1,b*b*t/2).astype(np.int64)
    ans=np.zeros(len(nn));mask=nn>0
    ans[mask]=2*sc.gammaincinv(nn[mask],u2[mask])
    return ans

def split(case,seed,m,jfixed=None,increment=False):
    n,k,p,q,x=[case[t] for t in ('n','k','p','q','x')]
    a,c,b,rho=case['abc_rho'];v=1-rho*rho;alpha=n/2
    u=qmc.Sobol(2*n+8,scramble=True,seed=seed+1507).random_base2(m)
    sz=len(u)
    if jfixed is None:
        J=poisson.ppf(u[:,0],c*c*x/2).astype(np.int64)
    else:
        J=np.full(sz,jfixed,dtype=np.int64)
    def w(r,js):
        return np.exp(sc.gammaln(alpha+r+js)-sc.gammaln(alpha+r)-sc.gammaln(alpha+js)+sc.gammaln(alpha))
    ww=w(p,J)
    if not increment:
        U=np.ones(sz); mask=J>0
        U[mask]=sc.betaincinv(alpha,J[mask],u[mask,1])
        W=norm.ppf(u[:,2:2+n]); E=norm.ppf(u[:,2+n:2+2*n])
        B=rho*W+np.sqrt(v)*E
        W[:,0]+=a*np.sqrt(U*x);B[:,0]+=b*np.sqrt(U*x)
        G=(np.sum(W*W,axis=1)/2)**p*np.exp(sc.gammaln(alpha)-sc.gammaln(alpha+p))
        S=sample_cp(b,(1-U)*x,u[:,-2],u[:,-1])
        return np.mean(ww*G*(np.sum(B*B,axis=1)+S)**q)
    # independent sample of the positive *difference measure* (4b)
    coef=p*ww/(alpha+J)
    if p>=1:
        U=sc.betaincinv(alpha,J+1,u[:,1])
        W=norm.ppf(u[:,2:2+n]); E=norm.ppf(u[:,2+n:2+2*n])
        B=rho*W+np.sqrt(v)*E
        W[:,0]+=a*np.sqrt(U*x); B[:,0]+=b*np.sqrt(U*x)
        G=(np.sum(W*W,axis=1)/2)**(p-1)*np.exp(sc.gammaln(alpha)-sc.gammaln(alpha+p-1))
        S=sample_cp(b,(1-U)*x,u[:,-4],u[:,-3])
        extra=np.where(u[:,-2]<rho*rho,-2*np.log(u[:,-1]),0.)
        return np.mean(coef*G*(np.sum(B*B,axis=1)+S+extra)**q)
    else:
        lam=sc.betaincinv(1-p,alpha+J+p,u[:,1])
        # C_p=Law of rho*W+sqrt(v)E with W length bias of power p.
        W=norm.ppf(u[:,2:2+n]); E=norm.ppf(u[:,2+n:2+2*n])
        B=rho*W+np.sqrt(v)*E
        G=(np.sum(W*W,axis=1)/2)**p*np.exp(sc.gammaln(alpha)-sc.gammaln(alpha+p))
        S1=sample_cp(b,(1-lam)*x,u[:,-4],u[:,-3])
        # beta_d: jump mean 2v and rate d^2/(2v)
        d=b-rho*a
        S2=v*sample_cp(d/np.sqrt(v),lam*x,u[:,-2],u[:,-1])
        return np.mean(coef*np.exp(-lam*x*a*a/2)*G*(np.sum(B*B,axis=1)+S1+S2)**q)

def exact_rational():
    # Independently expand determinant of n=k=3 Gaussian conditioned on a rounded,
    # *rotated* row-space direction e and nontrivial right congruence. p=q=1.
    # Predictor derived by differentiating (1) at s=0, not from Wick expansion.
    n=k=3
    V=sp.symbols('g0:12')
    G=sp.Matrix(n,k,lambda i,j:V[(k+1)*i+j])
    E=sp.Matrix(n,1,lambda i,j:V[(k+1)*i+k])
    rho=sp.Rational(3,5); sigma=sp.Rational(4,5)
    a=sp.Rational(-7,5);c=sp.Rational(6,5);b=sp.Rational(3,2)
    e=sp.Matrix([sp.Rational(3,5),sp.Rational(4,5),0])
    L=sp.Matrix([[2,1,0],[0,1,1],[0,0,3]])
    A=(G+e*sp.Matrix([[a,c,0]]))*L
    B=sp.Rational(5,3)*(rho*G[:,0]+sigma*E+b*e)
    poly=sp.Poly(sp.expand(A.det()**2*(B.T*B)[0]),*V)
    def gm(j): return sp.factorial2(j-1) if j else 1
    val=sum(co*math.prod(gm(j) for j in ex) for ex,co in poly.terms() if all(j%2==0 for j in ex))
    x=sp.Integer(1); h0=(a*a+c*c)/2; d=b-rho*a
    expected=((n+2*rho*rho+b*b*x)*(1+x*h0/(sp.Rational(n,2)))+(b*b-d*d)*x/(sp.Rational(n,2)))
    expected*=math.factorial(n)*L.det()**2*sp.Rational(25,9)
    assert sp.factor(val-expected)==0
    return dict(exact=str(val),terms=len(poly.terms()),scope="3 rows, width 3, nontrivial column congruence and rotated conditional vector")

def main():
    # n=k and n>k, ill-conditioned SPD, extremely opposed mean regression, rho near 1.
    configs=[
      (3,3,.81,-1.3,.7,1.1,2.2,19,1.7,.08,.2,.8),
      (4,4,.965,-.7,1.4,1.2,12.,21,.6,1.7,.35,.5),
      (4,3,.44,2.5,1.3,-1.9,3.5,27,2.2,.4,1.8,1.1),
      (2,2,.999,-.8,.6,1.0,60.,29,1.3,.15,1.2,.7),
      (3,2,.05,-1.5,.2,.6,4.,31,.7,1.2,.9,1.5),
      (3,3,.67,-1.1,1.5,1.6,4.,35,2.0,.53,2.2,1.4)]
    cases=[]
    for i,cfg in enumerate(configs):
        case=make_case(*cfg)
        raw=[direct(case,s+1827,17) for s in range(4)]
        mis=[split(case,s+12374,17) for s in range(4)]
        rel=abs(np.mean(raw)-np.mean(mis))/max(np.mean(raw),np.mean(mis))
        assert rel<.014,(cfg,raw,mis,rel)
        cases.append(dict(config=cfg,cond_number=float(np.linalg.cond(case['Sigma'])),recovered=case['abc_rho'],raw=raw,mixture=mis,relative=rel))
    increments=[]
    for cfg in [configs[0],configs[-1]]:
        case=make_case(*cfg)
        for j in [0,2]:
            f0=np.mean([split(case,s+1987,17,jfixed=j) for s in range(4)])
            f1=np.mean([split(case,s+1987,17,jfixed=j+1) for s in range(4)])
            delta=np.mean([split(case,s+3278,17,jfixed=j,increment=True) for s in range(4)])
            err=abs(f1-f0-delta)/delta
            assert err<.02,(cfg,j,f0,f1,delta,err)
            increments.append(dict(p=case['p'],q=case['q'],j=j,Kj=f0,Kj1=f1,positive_increment=delta,relative=err))
    res=dict(exact=exact_rational(),cases=cases,increment_checks=increments,max_relative=max(x['relative'] for x in cases),max_increment_error=max(x['relative'] for x in increments))
    print(json.dumps(res,indent=2))

if __name__=='__main__':main()
