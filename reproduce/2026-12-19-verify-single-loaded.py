"""Smoke tests for the one-loaded-block proof, not the proof."""
import itertools
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
# radial ring control, fractional powers below the convexity threshold
a=np.arange(8192)*2*np.pi/8192
for d in (.05,.2,.45,.5,1.75):
    for radius in (0.,.35,1.,1.65):
        t=np.linspace(0,2.3,80)[:,None]
        vals=np.mean(np.maximum(0,radius**2+t*t+2*t*radius*np.cos(a))**d,axis=1)
        assert np.all(np.diff(vals)>0), (d,radius)
print("20 radial shell cases; all consecutive differences positive")
# numeric conditioning, with one loaded target and correlated residual blocks
for rows,narrow,wide in [(2,1,2),(3,2,3),(4,2,4)]:
    rs=np.random.default_rng(20261219+rows)
    sig=rs.normal(size=(narrow+wide,narrow+wide))
    sig=sig@sig.T+np.eye(narrow+wide)
    x=ndtri(qmc.Sobol(rows*(narrow+wide),scramble=True,seed=20261219).random_base2(16))
    x=x.reshape(-1,rows,narrow+wide)@np.linalg.cholesky(sig).T
    y,z=x[:,:,:narrow],x[:,:,narrow:]
    P=[]
    for t in (0.,.75,1.5,3.):
        yy=y.copy(); yy[:,0,0]+=t
        det=np.linalg.det(yy.transpose(0,2,1)@yy)
        P.append(det)
    Z=np.linalg.det(z.transpose(0,2,1)@z)
    for p,q in itertools.product((.17,.65,1.1),(.15,.4,1.3)):
        vals=[np.mean(Z**p*D**q) for D in P]
        assert np.all(np.diff(vals)>0), (rows,narrow,wide,p,q,vals)
print("27 correlated Gaussian cases with noninteger powers; all consecutive differences positive")
