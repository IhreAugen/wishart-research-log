import numpy as np
from scipy.integrate import quad, dblquad
from math import sqrt
R=np.array([[.75,-.25],[-.25,.75]])
a=4
p0=.5
b=a-2*p0
q=64/3*(1-2*(.75)**1.5+(.5)**1.5)
one=8*(1-sqrt(3)/2)
assert abs(dblquad(lambda y,x:(1-(x+y)/4)**(-p0),0,1,lambda x:0,lambda x:1)[0]-q)<1e-13
assert abs(quad(lambda x:(1-x/4)**(-p0),0,1)[0]-one)<1e-13
ratio=q/one**2
print(f'original-product normalized {q:.12f}; tilted marginal {one:.12f}; excess over tilted-product {ratio:.12f}')
T=np.eye(2)/2
L=np.linalg.cholesky(R)
LT=np.linalg.det(np.eye(2)+2*R@T)**(-p0)*np.linalg.det(np.eye(2)+2*T)**(-b/2)
assert abs(LT-1/(8*sqrt(3)))<1e-14
rng=np.random.default_rng(64)
n=800000
Y=rng.standard_normal((n,3,2))
Z=rng.standard_normal((n,2))@L.T
K=(Y**2).sum(axis=1)+Z**2
mc=np.exp(-.5*K.sum(axis=1))
se=np.std(mc)/sqrt(n)
print(f'joint LT {LT:.12f}; simulated {mc.mean():.12f} +/- {se:.12f} (SE)')
assert abs(mc.mean()-LT)<5*se
