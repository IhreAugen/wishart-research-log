"""Exact determinant LT mixtures and independent randomized QMC for higher-rank theorem."""
import json, itertools
from pathlib import Path
import sympy as sp
import mpmath as mp
import numpy as np
from scipy.special import ndtri, gammaln
from scipy.stats import qmc,poisson,beta,gamma
R=sp.Rational
def det_expand(V,cs,us):
    vals=[]
    for r in range(len(cs)+1):
        for ix in itertools.combinations(range(len(cs)),r):
            X=sp.Matrix.hstack(*[cs[i] for i in ix]) if ix else None
            coeff=sp.factor(V.det()*(X.T*V.inv()*X).det()) if ix else sp.factor(V.det())
            assert coeff>=0
            vals.append((ix,coeff))
    P=sum(c*sp.prod(us[i] for i in ix) for ix,c in vals)
    return sp.factor(P),vals
def exact():
    out=[]
    for C in [sp.Matrix([[R(1,3),R(1,4)],[-R(1,5),R(1,3)],[0,0]]),
              sp.Matrix([[R(1,4),-R(1,5),R(1,6)],[R(1,3),R(1,4),-R(1,7)],[-R(1,7),R(1,6),R(1,5)],[0,0,0]])]:
        k,s=C.shape;us=sp.symbols('u:'+str(s));V=sp.eye(k)-C*C.T
        P,coeff=det_expand(V,[C[:,i] for i in range(s)],us)
        assert sp.expand(P-(V+sum((us[i]*C[:,i]*C[:,i].T for i in range(s)),sp.zeros(k))).det())==0
        assert sum(c for _,c in coeff)==1
        out.append(dict(kind="independent",rank=C.rank(),C=str(C),coeff=[(list(ix),str(c)) for ix,c in coeff]))
    # block diagonal covariance with 2x2 coupled and independent scalar
    S=sp.diag(sp.Matrix([[1,R(1,3)],[R(1,3),1]]),1);K=S.inv()
    v1=sp.Matrix([R(1,5),R(1,7),0]);d1=sp.Matrix([R(1,2),R(1,3)])
    v2=sp.Matrix([R(1,6),-R(1,4),0]);d2=sp.Matrix([R(2,3)])
    C=sp.Matrix.hstack(v1*d1.T,v2*d2.T)*S
    V=sp.eye(3)-C*K*C.T
    assert all(V[:i,:i].det()>0 for i in range(1,4))
    us=sp.symbols('u:2')
    P,coeff=det_expand(V,[v1,v2],us)
    for a in [(0,0,0),(1,2,3),(R(1,4),R(2,3),R(3,5))]:
        A=sp.diag(*a);Ktilt=(K+2*A).inv()
        Q1=(d1.T*Ktilt[:2,:2]*d1)[0];Q2=(d2.T*Ktilt[2:,2:]*d2)[0]
        assert sp.factor(P.subs({us[0]:Q1,us[1]:Q2})-(sp.eye(3)-C*(K-K*Ktilt*K)*C.T).det())==0
    out.append(dict(kind="signed component",rank=C.rank(),C=str(C),coeff=[(list(ix),str(c)) for ix,c in coeff]))
    return out
def transform_checks():
    mp.mp.dps=60
    C=mp.matrix([[mp.mpf(1)/3,mp.mpf(1)/4],[-mp.mpf(1)/5,mp.mpf(1)/3]])
    u=mp.matrix([.4,-.6]);b=mp.matrix([-.7,.3]);N=3;nu=mp.mpf(N)/2;x=mp.mpf('1.7');z=x*mp.mpf('.81')
    checks=[]
    for a in [(.05,.2),(.4,1.3),(2,5)]:
        T=mp.diag([2*t/(1+2*t) for t in map(mp.mpf,a)])
        V=mp.eye(2)-C*T*C.T;P=mp.det(V);u2=u-C*T*b
        y=x*(u2.T*(V**-1)*u2)[0]
        norm=mp.fprod((1+2*t)**(-nu) for t in map(mp.mpf,a))*mp.exp(-x*(b.T*T*b)[0]/2)
        f=lambda r,w:mp.hyp1f1(-r,nu,-w/2)
        for q in map(mp.mpf,['0.12','0.45','1.3','2.7']):
            L=lambda r,v:norm*P**r*f(r,v*y)
            for v in map(mp.mpf,['.08','.4','.9']):
                lhs=-mp.diff(lambda t:t**(-q)*L(q,t),v)
                rhs=q*v**(-q-1)*P*L(q-1,v)
                err=abs(lhs-rhs)/max(abs(rhs),mp.mpf('1e-50'))
                assert err<mp.mpf('1e-50')
                checks.append(float(err))
            # Poisson/Beta mixture using deterministic hypergeometric dimension shift;
            # ratio of central moments analytically includes Beta tilt normalization.
            lhs=norm*P**q*f(q,y+z)
            rhs=mp.mpf(0)
            for j in range(120):
                Pois=mp.exp(-z/2)*(z/2)**j/mp.factorial(j)
                ratio=mp.gamma(nu+j+q)*mp.gamma(nu)/(mp.gamma(nu+j)*mp.gamma(nu+q))
                rhs+=norm*P**q*Pois*ratio*mp.hyp1f1(-q,nu+j,-y/2)
            assert abs(lhs-rhs)/abs(lhs)<mp.mpf('1e-45')
    return dict(derivative_cases=len(checks),max_relative_error=max(checks),poisson_checks=12)
def Kdet(N,d,q):
    return np.exp(sum(q*np.log(2)+gammaln((N-i)/2+q)-gammaln((N-i)/2) for i in range(d)))
def detpow(X,q):
    gram=np.einsum('...ni,...nj->...ij',X,X)
    D=np.linalg.det(gram)
    return np.maximum(D,0)**q
def actual(f,m,seed,mixture):
    C=np.array(f['C']);d,s=C.shape;N=f['N'];k=d+1;q=f['q'];h=np.array(f['h']);u=np.array(f['u']);b=np.array(f['b']);x=f['x']
    if mixture:
        nvar=N*(s+d)+2+2*s
        uv=qmc.Sobol(nvar,scramble=True,seed=seed).random_base2(m)
        vnormal=ndtri(np.clip(uv[:,:N*(s+d)],1e-15,1-1e-15)).reshape(-1,N,s+d)
        j=poisson.ppf(uv[:,-2-2*s],x*u[-1]**2/2).astype(int)
        v=np.ones(len(j));ix=j>0
        v[ix]=beta.ppf(uv[ix,-1-2*s],N/2+q,j[ix])
        # Y residual scalar columns independent; conditional E active = Y C^T + residual
        Y=vnormal[:,:,:s];E=Y@C.T+vnormal[:,:,s:]@np.linalg.cholesky(np.eye(d)-C@C.T).T
        E[:,0,:]+=np.sqrt(x*v)[:,None]*u[:d];Y[:,0,:]+=np.sqrt(x*v)[:,None]*b
        Z2=np.sum(Y*Y,axis=1)
        for i in range(s):
            cnt=poisson.ppf(uv[:,-2*s+2*i],(1-v)*x*b[i]**2/2).astype(int)
            z=cnt>0
            Z2[z,i]+=gamma.ppf(uv[z,-2*s+2*i+1],cnt[z],scale=2)
        val=detpow(E,q)*v**(-q)/Kdet(N,d,q)*np.prod((Z2+.3)**h,axis=1)
    else:
        nvar=N*(s+k);uv=qmc.Sobol(nvar,scramble=True,seed=seed).random_base2(m)
        z=ndtri(np.clip(uv,1e-15,1-1e-15)).reshape(-1,N,s+k)
        C0=np.vstack((C,np.zeros((1,s))))
        Y=z[:,:,:s];E=Y@C0.T+z[:,:,s:]@np.linalg.cholesky(np.eye(k)-C0@C0.T).T
        Y[:,0,:]+=np.sqrt(x)*b;E[:,0,:]+=np.sqrt(x)*u
        Z2=np.sum(Y*Y,axis=1)
        val=detpow(E,q)/Kdet(N,k,q)*np.prod((Z2+.3)**h,axis=1)
    return float(np.mean(val))
def simulation():
    fixtures=[]
    for d in (2,3):
        C=np.array([[.38,.25],[-.3,.45]]) if d==2 else np.array([[.38,.25,-.13],[-.3,.45,.15],[.14,-.22,.35]])
        for q,h,x in [(0.18,[.6,1.1,.7],.8),(.73,[.4,1.4,.55],2.2),(1.45,[.35,.9,1.25],3.)]:
            f=dict(N=d+1,C=C.tolist(),q=q,h=h[:d],u=[.3,-.55,.8,1.2][:d]+[1.1],b=[-.5,.85,-.3][:d],x=x)
            fixtures.append(f)
    out=[]
    for i,f in enumerate(fixtures):
        a=[actual(f,17 if i==5 else 15,244+i*19+j,False) for j in range(8)]
        b=[actual(f,17 if i==5 else 15,500+i*19+j,True) for j in range(8)]
        err=abs(np.mean(a)-np.mean(b));se=np.sqrt(np.var(a,ddof=1)/8+np.var(b,ddof=1)/8)
        out.append(dict(**f,direct=a,mixture=b,relative_error=float(err/np.mean(a)),z=float(err/se)))
        print(i,out[-1]['relative_error'],out[-1]['z'],flush=True)
    return out
if __name__=='__main__':
    out=dict(exact=exact(),transform_checks=transform_checks(),qmc=simulation())
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
