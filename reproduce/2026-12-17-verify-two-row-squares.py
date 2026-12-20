import sympy as S
from functools import lru_cache
x,y,z,u,v,w,t,L,M,N,r=S.symbols("x y z u v w t L M N r",real=True)
@lru_cache(None)
def mom(i,j,k):
    if min(i,j,k)<0:return 0
    if i+j+k==0:return 1
    if (i+j+k)%2:return 0
    if i:return S.expand((i-1)*mom(i-2,j,k)+k*r*mom(i-1,j,k-1))
    if j:return (j-1)*mom(0,j-2,k)
    return (k-1)*mom(0,0,k-2)
def moment(a,b):
    acc=0
    for powers,co in S.Poly(a*b,(x,y,z,u,v,w)).terms():
        acc+=co*mom(*powers[:3])*mom(*powers[3:])
    return S.Poly(acc,t)

def verify():
    c=[
        192*(1+4*r**2+r**4),
        192*((1+2*r**2)*(L**2+N**2)+2*r*(r**2+2)*L*N+(1+4*r**2+r**4)*M**2),
        24*((L**2+4*r*L*N+N**2)**2+6*(1-r**2)*L**2*N**2
            +(1+4*r**2+r**4)*M**4+M**2*((2+4*r**2)*L**2+4*r*(r**2+2)*L*N+(8+10*r**2)*N**2)),
        24*N**2*(L**2+M**2)*((L+r*N)**2+(1-r**2)*N**2+(1+r**2)*M**2),
        3*N**4*(L**2+M**2)**2,
    ]
    P=moment(((x+t*L)*v-(y+t*M)*u)**4,((z+t*N)**2+w**2)**2)
    assert S.expand(P.as_expr()-sum(a*t**(2*j) for j,a in enumerate(c)))==0
    assert S.expand((1+2*r**2)**2-r**2*(r**2+2)**2-(1-r**6))==0
    assert S.expand((2+4*r**2)*(8+10*r**2)-4*r**2*(r**2+2)**2
                    -(16+36*r**2+24*r**4-4*r**6))==0
    return S.lambdify((L,M,N,r,t),sum(a*t**(2*j) for j,a in enumerate(c)),'numpy')

if __name__=='__main__':
    from itertools import product
    import numpy as np
    from numpy.polynomial.hermite_e import hermegauss
    f=verify()
    q,wg=hermegauss(5)
    ix=np.array(list(product(range(5),repeat=6)))
    a,b,d,e,g,h=q[ix].T
    wg=np.prod((wg/np.sqrt(2*np.pi))[ix],axis=1)
    max_err=0
    for rr,loads,tt in product((-.99,-.3,0.,.99),((1.,-2.,-1.),(1.,0.,-1.),(0.,2.,0.),(0.,0.,0.)),(0.,.375,2.)):
        ll,mm,nn=loads
        z=rr*a+np.sqrt(1-rr**2)*d
        w=rr*e+np.sqrt(1-rr**2)*h
        obs=np.dot(wg,((a+tt*ll)*g-(b+tt*mm)*e)**4*(((z+tt*nn)**2+w**2)**2))
        pred=f(ll,mm,nn,rr,tt)
        max_err=max(max_err,abs(obs-pred)/max(1.,abs(pred)))
    assert max_err<1e-11,max_err
    print('PASS: polynomial + two determinant identities; 48 Gauss-Hermite checks, max relative error',max_err)
