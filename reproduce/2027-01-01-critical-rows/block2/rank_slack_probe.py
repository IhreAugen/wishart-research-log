import numpy as np
from scipy.special import hyp1f1
from itertools import product
# Dimension D of cross-null complement (and noncentral chi moment).
# Input variance S=1 by homogeneity. h(z)=1F1(-p;D/2;-z/2), z=mu^2 t^2/S.
# For spherical coordinate lambda=b^2/S, use angular Laplacian for function f(lambda).
# Δ f(lambda)=[4lambda(1-lambda)f''+(2-2(D+1)lambda)f']/S.
# log J=p log S+log h; derivative lambda = -mu^2 log h_z.
for D,r in product([1,2,3,4,6,10],[.01,.1,.3,.49,.8,1,1.5,2,4]):
 p=r/2;nu=D/2
 M,L=np.meshgrid(np.geomspace(.001,1000,300),np.r_[0,np.geomspace(1e-6,.1,50),np.linspace(.1,.9,81),1-np.geomspace(.1,1e-9,100),1])
 z=M*M*(1-L)
 h=hyp1f1(-p,nu,-z/2);hp=p/(2*nu)*hyp1f1(1-p,nu+1,-z/2);hpp=p*(p-1)/(4*nu*(nu+1))*hyp1f1(2-p,nu+2,-z/2)
 dl=-M*M*hp/h;ddl=M**4*(hpp/h-(hp/h)**2)
 delta_log=(D-1)*r+4*L*(1-L)*ddl+(2-2*(D+1)*L)*dl
 # grad_w log J squared = (r - 2L dl)^2 (1-L) (since S=1).
 asym=delta_log+(r-2*L*dl)**2*(1-L)
 def mn(A):
  i=np.unravel_index(np.nanargmin(A),A.shape);return '%.8g at mu %.6g lambda %.9f'%(A[i],M[i],L[i])
 print(D,r,'log',mn(delta_log),'asymmetric',mn(asym),flush=True)
