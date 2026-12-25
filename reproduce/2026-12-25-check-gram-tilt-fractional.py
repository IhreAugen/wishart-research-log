"""Scalar-narrow block fractional-power numerical check; not used for proof."""
from math import comb,prod
import numpy as np
from scipy.special import roots_hermitenorm,roots_genlaguerre,gamma,hyp1f1
def nm(k):return prod(range(1,k,2))
def chi(d,j):return prod(d+2*i for i in range(j))
def grid(df,nquad):
    u,w=roots_hermitenorm(nquad)
    r,v=roots_genlaguerre(nquad,df/2-1)
    return u[:,None],2*r[None,:],(w/np.sqrt(2*np.pi))[:,None]*(v/gamma(df/2))[None,:]
def psi(q,x):return 2**q*gamma(1+q)*hyp1f1(-q,1,-x/2)
def exactish(p,q,C,a,c,b,t,nquad=100):
    u,s,w=grid(1,nquad)
    D=(u+t*a)**2+s
    m=(C*u+t*b)**2+C*C*s
    # Independently integrate G's original noncentral absolute even moment.
    lam=(t*c)**2*s/D
    orig=np.sum(w*D**p*psi(q,m)*sum(comb(2*p,2*j)*nm(2*p-2*j)*lam**j for j in range(p+1)))
    lifted=0.
    for j in range(p+1):
        u,s,w=grid(1+2*j,nquad)
        D=(u+t*a)**2+s;m=(C*u+t*b)**2+C*C*s
        lifted+=comb(2*p,2*j)*nm(2*p-2*j)*(t*c)**(2*j)*chi(1,j)*np.sum(w*D**(p-j)*psi(q,m))
    return orig,lifted
err=0;min_inc=float('inf');rows=0
for p,q,C,a,c,b in [(2,.23,.9,1.1,-.5,-1.3),(3,1.37,1.7,-.5,.8,1.4),(4,.51,-.8,.3,1.5,-.9)]:
    last=-1
    for t in (0.,.1,.5,1.,2.,4.):
        x,y=exactish(p,q,C,a,c,b,t)
        rel=abs(x-y)/max(x,y)
        err=max(err,rel);assert rel<2e-11
        if last>=0:min_inc=min(min_inc,(y-last)/last);assert y>last
        last=y;rows+=1
    print(p,q,'last',last)
print('PASS',rows,'fractional fixtures; max relative discrepancy',err,'min relative increment',min_inc)
