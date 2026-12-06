from fractions import Fraction as F
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
from sympy import symbols, diff, simplify
x,y,z,p,c=symbols('x y z p c')
t=x+y; t2=x*x+y*y+2*z*z
C2=(t*t+2*t2)/3
C11=2*(t*t-t2)/3
f=(p*(p+1)/(c*(c+1))*C2 + p*(p-F(1,2))/(c*(c-F(1,2)))*C11)/2
raw=simplify(diff(f,x,y)-diff(f,z,2)/4)
assert simplify(raw-p*(p-F(1,2))/(c*(c-F(1,2))))==0
assert raw.subs({p:F(1,4),c:2})==F(-1,48)
print('rank-two Laplace obstruction:',raw,raw.subs({p:F(1,4),c:2}))
# m=a=4, endpoint k1=k2=2, powers p1=p2=1; p0=1/4.
# Both matrix-beta shape parameters are 1. Gaussian projection gives
# U=(A+B)^(-1/2) A (A+B)^(-1/2) with independent 2-row Gram matrices.
def run(seed, j):
    z=ndtri(qmc.Sobol(16,scramble=True,seed=seed).random_base2(j)).reshape(-1,2,2,2,2)
    w=np.swapaxes(z,-2,-1)@z
    a,b=w[:,:,0],w[:,:,1]
    eig,V=np.linalg.eigh(a+b)
    inv=(V*eig[:,:,None,:]**(-.5))@np.swapaxes(V,-2,-1)
    u=inv@a@inv
    I=np.eye(2)
    lhs=np.linalg.det(I+u)
    control=np.mean(lhs**(-2),axis=0)
    d=2-.25
    v,w=u[:,0],u[:,1]
    g=[]
    for rho in (0,.5,1):
        # Schur in the two endpoint coordinates: first diag I+v, cross rho sqrt(v)sqrt(w).
        # Sylvester removes sqrt(v) from the reduced determinant.
        s=np.linalg.det(I+w) * np.linalg.det(I+v-rho*rho*v@w@np.linalg.inv(I+w))
        if rho==1: assert np.allclose(s,np.linalg.det(I+v+w),rtol=1e-12,atol=1e-12)
        if rho==0: assert np.allclose(s,lhs.prod(axis=1),rtol=1e-12,atol=1e-12)
        g.append(16*np.mean(s**(-d)))
    print(seed,j,control,g)
for j in (14,17):
 for seed in (5,13,24):run(seed,j)
