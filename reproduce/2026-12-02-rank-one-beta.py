import numpy as np
from scipy.special import roots_jacobi, hyp2f1
for a,p in [(21/4,9/20),(2,1/4)]:
    c=a/2; d=c-p
    prev=None
    for n in (24,48,96):
        x,w=roots_jacobi(n,c-p-1,p-1); u=(1+x)/2; w=w/w.sum()
        k=u[:,None]*u[None,:]; f=1+u[:,None]+u[None,:]+k
        r=[2**(2*p)*np.sum((w[:,None]*w[None,:])*(f-overlap*k)**(-d)) for overlap in (0,.25,.5,.75,1)]
        assert all(x<y for x,y in zip(r,r[1:]))
        assert abs(r[0]-(2**p*hyp2f1(d,p,c,-1))**2)<1e-10
        if prev is not None: assert np.max(np.abs(np.array(r)-prev))<1e-10
        prev=np.array(r)
    print(a,p, ['%.12f'%v for v in r])
