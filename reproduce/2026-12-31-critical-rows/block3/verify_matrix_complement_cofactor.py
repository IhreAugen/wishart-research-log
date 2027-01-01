"""Cofactor transform raw Wick, fractional Gaussian replays, and exact signs
of equal-saturated zero-complement-loading obstructions.
"""
from pathlib import Path
import sys, json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'block2'))
from verify_scalar_first_obstructions import determinant,power,mul,conditional,row_mom
from verify_multiscalar_higher_rank import Kdet,detpow
from fractions import Fraction as F
from math import comb,prod
import sympy as S
import numpy as np
from scipy.special import ndtri,hyp1f1,gammaln
from scipy.stats import qmc,poisson,beta
def raw():
    out=[]
    for N,d,q in [(2,1,1),(2,1,2),(3,2,1),(3,2,2),(3,2,3),(4,3,1),(4,3,2)]:
        P=power(determinant(N,list(range(d))),q-1,N)
        Q={((),)+k:v for k,v in determinant(N-1,list(range(d))).items()}
        P=mul(P,Q)
        C=[[int(i==j) for i in range(d)] for j in range(d)]
        v=[1]+[0]*(d-1)
        if q==1:
            assert all(not key[0] for key in P)
            mom=row_mom(C,[0]*d)
            coef=[sum(c*prod(mom(kk)[0] for kk in key) for key,c in P.items())]
        else:coef=conditional(P,C,v,N,True)
        norm=coef[0]
        expected=[F(comb(q-1,j),2**j)/prod(F(N,2)+1+i for i in range(j)) for j in range(q)]
        actual=[i/norm for i in coef]
        while actual and actual[-1]==0:actual.pop()
        assert actual==expected,(N,d,q,actual,expected)
        out.append(dict(N=N,d=d,q=q,normalized=list(map(str,expected))))
    return out
def cofactor_sim():
    rec=[]
    for i,(N,d,q,w) in enumerate([(3,2,.12,.4),(3,2,.4,3.),(4,3,.25,1.4),(4,3,1.7,2.),(4,2,.7,4.)]):
        expected=float(hyp1f1(1-q,N/2+1,-w/2));vals=[]
        for j in range(8):
            g=ndtri(np.clip(qmc.Sobol(N*d,scramble=True,seed=840+i*16+j).random_base2(15),1e-15,1-1e-15)).reshape(-1,N,d)
            g[:,0,0]+=np.sqrt(w)
            gram=g.transpose(0,2,1)@g;lower=g[:,1:,:].transpose(0,2,1)@g[:,1:,:]
            D=np.maximum(np.linalg.det(gram),1e-300);D0=np.maximum(np.linalg.det(lower),0)
            vals.append(float(np.mean(D**q*np.clip(D0/D,0,1))/(Kdet(N,d,q)*(N-d)/N)))
        err=abs(np.mean(vals)-expected);se=np.std(vals,ddof=1)/np.sqrt(len(vals))
        rec.append(dict(N=N,d=d,q=q,w=w,expected=expected,replays=vals,relative=float(err/expected),z=float(err/se)))
        print('cofactor',i,rec[-1]['relative'],rec[-1]['z'],flush=True)
    return rec
def adjacent(f,seed,m,mix,readout):
    N=k=3;d=s=2;C=np.array([[.45,.23],[-.17,.72]])
    # non-diagonal residual of complementary block
    S0=np.array([[1,.3],[.3,1]]);K=np.linalg.inv(S0)
    q=f['q'];p=f['p'];x=f['x'];u=np.array([.25,-.4,1.2]);A=np.array([[.25,.12],[.12,.22]])
    if mix:
        uv=qmc.Sobol(N*(d+s)+2,scramble=True,seed=seed).random_base2(m)
        G=ndtri(np.clip(uv[:,:-2],1e-15,1-1e-15)).reshape(-1,N,d+s)
        j=poisson.ppf(uv[:,-2],x*u[-1]**2/2).astype(int)
        v=np.ones(len(j));ix=j>0;v[ix]=beta.ppf(uv[ix,-1],N/2,j[ix])
        Y=G[:,:,:s]@np.linalg.cholesky(S0).T
        B=Y@K@C.T+G[:,:,s:]@np.linalg.cholesky(np.eye(d)-C@K@C.T).T
        B[:,0,:]+=np.sqrt(v*x)[:,None]*u[:d]
        w=np.exp(gammaln(N/2+q+j)-gammaln(N/2+q)-gammaln(N/2+j)+gammaln(N/2))
        D=detpow(B,q)*w/Kdet(N,d,q)
    else:
        uv=qmc.Sobol(N*(k+s),scramble=True,seed=seed).random_base2(m)
        G=ndtri(np.clip(uv,1e-15,1-1e-15)).reshape(-1,N,k+s)
        C0=np.vstack((C,np.zeros((1,s))))
        Y=G[:,:,:s]@np.linalg.cholesky(S0).T
        B=Y@K@C0.T+G[:,:,s:]@np.linalg.cholesky(np.eye(k)-C0@K@C0.T).T
        B[:,0,:]+=np.sqrt(x)*u
        D=detpow(B,q)/Kdet(N,k,q)
    if readout=='det':f0=detpow(Y,p)
    elif readout=='full_matrix_LT':f0=np.exp(-np.einsum('...ni,ij,...nj->...',Y,A,Y))
    else:raise ValueError
    return float(np.mean(D*f0))
def adjacent_sim():
    rec=[]
    for i,(q,p,x) in enumerate([(.17,.6,.9),(.35,1.35,2.1),(1.65,.45,3.2)]):
        f=dict(q=q,p=p,x=x)
        for opt in ['det','full_matrix_LT']:
            M=[adjacent(f,2010+i*16+j,15,False,opt) for j in range(8)]
            U=[adjacent(f,2100+i*16+j,15,True,opt) for j in range(8)]
            err=abs(np.mean(M)-np.mean(U));se=np.sqrt(np.var(M,ddof=1)/8+np.var(U,ddof=1)/8)
            row=dict(**f,readout=opt,direct=M,mixture=U,relative=float(err/np.mean(M)),z=float(err/se))
            rec.append(row);print('adjacent',i,opt,row['relative'],row['z'],flush=True)
    return rec
def tail_upper(a,alpha,M=120):
    # All even binomial coefficients after constant negative.
    # Compute exact rational partial sum, an upper bound on I(alpha).
    c=F(1);total=1/(alpha-a)-1/alpha
    for n in range(1,2*M+1):
        c=c*(a-(n-1))/n
        if n%2==0:
            assert c<0
            total+=c*(1/(n-alpha)+1/(n+alpha-a))
    # |binom(a,n)|<=a/n, denominators n-alpha>=n/2 for n>=4;
    # sum of even tails <=3a/(4 M) via integral test.
    tail=3*a/(4*M)
    return total,tail
def obstruction():
    rec=[]
    for q,p in [(F(1,10),F(1,10)),(F(1,4),F(1,8)),(F(2,5),F(1,20)),(F(1,4),F(1,2)),(F(1,10),F(7,10))]:
        s=p+q
        if s<F(1,2):
            a=2*q;alpha=1+2*s
            upper,err=tail_upper(a,alpha)
            calib,tail=tail_upper(a,a+1)
            assert upper<0
            assert calib>=0 and calib-tail<=0
            rec.append(dict(q=str(q),p=str(p),case='fractional tail',upper_approx=float(upper),sign='negative via exact rational bound',calibration_interval=[float(calib-tail),float(calib)]))
        else:
            grad=q*(2*q-1)/(2*(2*s-1))
            assert grad<0
            rec.append(dict(q=str(q),p=str(p),case='finite second moment N=2',derivative=str(grad)))
    return rec
def finite_witness():
    de=S.Rational(1,10**16);x1=S.Rational(1,10**10);x2=S.Rational(1,10**4)
    cov=S.Matrix([[1,1,0,0,0],[1,2+de**2,0,1,0],[0,0,1+de**2,0,1],[0,1,0,1,0],[0,0,1,0,1]])
    assert all(cov[:i,:i].det()>0 for i in range(1,6))
    assert cov.det()==de**4
    gap=-x2/160+16*x1+8*S.sqrt(de)
    assert gap==S.Rational(-2717,5*10**9) and gap<0
    return dict(N=2,q='1/4',p='1/2',delta=str(de),x1=str(x1),x2=str(x2),covariance=[[str(cov[i,j]) for j in range(5)] for i in range(5)],determinant=str(cov.det()),certified_normalized_gap_upper=str(gap))
if __name__=='__main__':
    out=dict(raw=raw(),obstruction=obstruction(),finite_witness=finite_witness(),cofactor_qmc=cofactor_sim(),adjacent_qmc=adjacent_sim())
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
