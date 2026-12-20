"""Exact Wick + Gram test for two asymmetric endpoint exponents."""
import sympy as S
from functools import lru_cache
from itertools import product
x,y,z,u,v,w,t,L,M,N,r,s,b=S.symbols("x y z u v w t L M N r s b",real=True)

@lru_cache(None)
def mom(i,j,k):
    if min(i,j,k)<0:return 0
    if i+j+k==0:return 1
    if (i+j+k)%2:return 0
    if i:return S.expand((i-1)*mom(i-2,j,k)+k*r*mom(i-1,j,k-1))
    if j:return (j-1)*mom(0,j-2,k)
    return (k-1)*mom(0,0,k-2)

def moment(p,q):
    acc=0
    a=((x+t*L)*v-(y+t*M)*u)**(2*p)
    d=((z+t*N)**2+w**2)**q
    for powers,co in S.Poly(a*d,(x,y,z,u,v,w)).terms():
        acc+=co*mom(*powers[:3])*mom(*powers[3:])
    return S.Poly(acc,t)

def positive(poly, strict=False):
    sr=S.Poly(S.expand(poly),r)
    assert all(k%2==0 for (k,),c in sr.terms())
    # s=r^2=b/(1+b); nonnegative coefficients imply positivity for 0<=s<1.
    deg=max(k//2 for (k,),c in sr.terms())
    tr=S.Poly(sum(c*b**(k//2)*(1+b)**(deg-k//2) for (k,),c in sr.terms()),b)
    assert all(c>=0 for c in tr.all_coeffs()),(poly,tr)
    if strict: assert tr.nth(0)>0

def quadratic(q):
    G=S.hessian(q,(L,N))/2
    vec=S.Matrix([L,N])
    assert S.expand((vec.T*G*vec)[0]-q)==0
    positive(G[0,0],True)
    positive(G.det(),True)

def verify(p,q):
    P=moment(p,q)
    assert all(k%2==0 for (k,),c in P.terms())
    c=[S.expand(P.nth(2*j)) for j in range(6)]
    center=(1152 if p==2 else 5760)
    assert S.expand(c[0]-center*(1+6*r**2+3*r**4))==0
    # Remove plainly nonnegative factors and positive constants.
    norm={(2,3):[576,144,24*N**2,6*N**4*(L**2+M**2),3],
          (3,2):[2880,720,120*(L**2+M**2),30*N**2*(L**2+M**2)**2,15]}[p,q]
    d=[S.cancel(c[j+1]/norm[j]) for j in range(5)]
    assert S.expand(d[4]-N**(2*q)*(L**2+M**2)**p)==0
    for j in (0,3):
        d0=d[j].coeff(M,0)
        quadratic(d0)
        positive(d[j].coeff(M,2),True)
        assert S.expand(d[j]-d0-M**2*d[j].coeff(M,2))==0
    for j in (1,2):
        p0=S.Poly(d[j].coeff(M,0),L,N)
        a,b0,c0,d0,e=[p0.coeff_monomial(L**(4-k)*N**k) for k in range(5)]
        h=3*r**2
        G=S.Matrix([[a,b0/2,h],[b0/2,c0-2*h,d0/2],[h,d0/2,e]])
        vec=S.Matrix([L**2,L*N,N**2])
        assert S.expand((vec.T*G*vec)[0]-p0.as_expr())==0
        for k in (1,2,3):positive(G[:k,:k].det(),True)
        q2=d[j].coeff(M,2); m4=d[j].coeff(M,4)
        quadratic(q2)
        positive(m4,True)
        assert S.expand(d[j]-p0.as_expr()-M**2*q2-M**4*m4)==0
    return S.lambdify((L,M,N,r,t),P.as_expr(),'numpy')

if __name__=='__main__':
    import numpy as np
    from numpy.polynomial.hermite_e import hermegauss
    g,wg=hermegauss(6)
    ix=np.array(list(product(range(6),repeat=6)))
    a,noise_v,d,e,g,h=g[ix].T
    wg=np.prod((wg/np.sqrt(2*np.pi))[ix],axis=1)
    err=0.; runs=0
    for p,q in ((2,3),(3,2)):
        f=verify(p,q)
        for rr,loads,tt in product((-.999,-.3,0.,.999),((1.,-2.,-1.),(1.,0.,-1.),(0.,2.,0.),(0.,0.,0.)),(0.,.375,2.)):
            ll,mm,nn=loads
            noise_z=rr*a+np.sqrt(1-rr**2)*d
            noise_w=rr*e+np.sqrt(1-rr**2)*h
            obs=np.dot(wg,((a+tt*ll)*g-(noise_v+tt*mm)*e)**(2*p)*(((noise_z+tt*nn)**2+noise_w**2)**q))
            pred=f(ll,mm,nn,rr,tt)
            err=max(err,abs(obs-pred)/max(1.,abs(pred))); runs+=1
    assert err<1e-11,err
    print("PASS exact coefficient and Gram signs;",runs,"independent Gauss-Hermite checks, max relative error",err)
