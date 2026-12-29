"""Non-certified two-estimator replay for fully noninteger first/scalar powers.
Independent raw determinant reweighting vs Bartlett shift, plus exact-coefficient
scalar hypergeometric prediction. Fixed fixtures, no after-the-fact selection."""
import numpy as np
import mpmath as mp
from fractions import Fraction as F
from scipy.special import ndtri,gammaincinv,gammaln
from scipy.stats import qmc
from verify_scalar_powers import rank_polys,weights,add,outer
import json
mp.mp.dps=60
def m(x):return mp.mpf(x.numerator)/x.denominator if isinstance(x,F) else mp.mpf(x)
def analytic(N,k,a,h,rho,S,V0,eta,w):
    z=mp.mpf(N)/2;t=1-m(rho);a=m(a);h=m(h);r=m(rho)
    X=mp.hyp2f1(-a,-h,z,t)
    U=(z+h)/z*mp.hyp2f1(-a,-h,z+1,t)
    V=(z+h)/z*mp.hyp2f1(1-a,-h,z+1,t)
    W=(z+h)*(z+h+1)/(z*(z+1))*mp.hyp2f1(1-a,-h,z+2,t)
    Xm=mp.hyp2f1(1-a,-h,z,t)
    assert abs(X-r*Xm-t*V)<mp.mpf('1e-45')*max(1,abs(X))
    assert abs(U-r*V-t*W)<mp.mpf('1e-45')*max(1,abs(U))
    P,A,C,E,Wp=rank_polys(S,V0,eta,w)
    # independent product for falling factor (N-j)_(k-j)
    av=[mp.ff(N-j,k-j)*mp.ff(N+2*a,j) for j in range(k+1)]
    a0=av[0]
    H0=a0*(sum(m(v) for v in P)+sum(m(v) for v in C)+(1+h/z)*(sum(m(v) for v in A)+sum(m(v) for v in Wp)))
    H1=sum(m(v)*av[j]*X for j,v in enumerate(P))
    H1+=sum(m(Wp[j])*av[j+1]*U for j in range(k))
    for j in range(k):
        da=av[j+1]-av[j]
        H1+=m(C[j])*(av[j]*X+r*da*Xm)+m(A[j])*(av[j]*U+t*da*W)-2*m(E[j])*mp.sqrt(r*t)*da*V
    scale=2**h*mp.gamma(z+h)/mp.gamma(z)
    return float(H0*scale),float(H1*scale)
def run(N,r,k,alpha,h,seed,pow2=17,scrambles=4):
    rng=np.random.default_rng(seed)
    S0=rng.integers(-2,3,size=(k,k))
    S=[[F(int(S0[i]@S0[j]),5)+F(i==j,2) for j in range(k)] for i in range(k)]
    L0=[[F(int(x),3) for x in row] for row in rng.integers(-2,3,size=(r-1,k))]
    V0=[[sum(row[i]*row[j] for row in L0) for j in range(k)] for i in range(k)]
    eta=[F(int(x),2) for x in rng.integers(-2,3,size=k)]
    w=[F(int(x),2) for x in rng.integers(-2,3,size=k)]
    rr,tt=(F(3,5),F(4,5)) if seed%2 else (F(12,13),F(5,13));rho=rr*rr;tau=tt*tt
    xi=[rr*x+tt*y for x,y in zip(eta,w)]
    C0=add(S,outer(xi,xi))
    C=[C0[i]+[rr*xi[i]] for i in range(k)]+[[rr*x for x in xi]+[rho]]
    L=[row+[F(0)] for row in L0]+[[(eta[i]-rr*xi[i])/tt for i in range(k)]+[tt]]
    H0,H1=analytic(N,k,alpha,h,rho,S,V0,eta,w)
    L=np.array(L,dtype=float);CF=np.array(C,dtype=float);chol=np.linalg.cholesky(CF)
    a=float(alpha);hh=float(h)
    ed=np.exp(np.sum(a*np.log(2)+gammaln((N-np.arange(r))/2+a)-gammaln((N-np.arange(r))/2)))
    d=N*r+N*(k+1)+r
    def H(A,g):
        B=A@L+g
        D=np.linalg.det(np.transpose(B[:,:,:k],(0,2,1))@B[:,:,:k])
        R=np.sum(B[:,:,k]**2,axis=1)
        return np.maximum(D,0)*R**hh
    rec=[]
    for it in range(scrambles):
        u=qmc.Sobol(d=d,scramble=True,seed=seed*10+it).random_base2(pow2)
        A=ndtri(u[:,:N*r]).reshape(-1,N,r)
        E=ndtri(u[:,N*r:N*(r+k+1)]).reshape(-1,N,k+1)@chol.T
        Q,R=np.linalg.qr(A,mode='reduced')
        j=np.arange(r);sgn=np.where(R[:,j,j]>=0,1.,-1.)
        Q=Q*sgn[:,None,:];R=R*sgn[:,:,None]
        diag2=R[:,j,j]**2
        det=np.prod(diag2,axis=1)
        R[:,j,j]=np.sqrt(diag2+2*gammaincinv(a,u[:,N*(r+k+1):]))
        Hraw=H(A,E);Ht=H(Q@R,E)
        rec.append([float(np.mean(Hraw)),float(np.mean(Hraw*det**a/ed)),float(np.mean(Ht))])
    mean=np.mean(rec,axis=0)
    rel=[float((mean[0]-H0)/H0),float((mean[1]-H1)/H1),float((mean[2]-H1)/H1)]
    return dict(N=N,r=r,k=k,alpha=str(alpha),h=str(h),rho=str(rho),analytic=[H0,H1],qmc_mean=list(mean),replicates=rec,relative_errors=rel)
def main():
    out=[]
    for N,r,k,a,h,seed in [
        (2,2,2,F(1,3),F(7,5),601),(2,2,2,F(7,4),F(1,3),602),
        (3,3,3,F(2,7),F(4,3),603),(3,3,3,F(5,3),F(3,5),604),
        (4,4,4,F(3,5),F(7,5),605),(4,2,3,F(4,3),F(1,4),606)
    ]:
        z=run(N,r,k,a,h,seed);out.append(z)
        print(z["N"],z["r"],z["k"],z["alpha"],z["h"],z["relative_errors"],flush=True)
    with open("verify_full_fractional_qmc.json","w") as f:json.dump(out,f,indent=2)
if __name__=="__main__":main()
