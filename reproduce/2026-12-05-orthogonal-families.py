from fractions import Fraction as F
from scipy.special import ndtri, gammaincinv, multigammaln
from scipy.stats import qmc
import numpy as np
def normal(seed,d,l=17):
 return qmc.Sobol(d,scramble=True,seed=seed).random_base2(l)
def logdet(x):
 return np.log(np.linalg.svd(x,compute_uv=False)).sum(axis=-1)*2
a=4;p0=.25;pi=.2;b=a-2*p0
s=(.75,1.2,.5,1.5);k=(1,2,1,2)
def mom(df,dim,p,scale):
 return -p*dim*np.log(2*scale)+multigammaln(df/2-p,dim)-multigammaln(df/2,dim)
fac=[mom(a,dim,pi,1+ss) for dim,ss in zip(k,s)]
def pair(x,noise,index):
 j=2*index
 y=np.sqrt(s[j])*x[:,:,:1]+noise[:,:,:1]
 w=np.sqrt(s[j+1])*x+noise[:,:,1:]
 return np.exp(-pi*(logdet(y)+logdet(w))-sum(fac[j:j+2]))
def direct(seed):
 w=ndtri(normal(seed,40)).reshape(-1,4,10)
 x=w[:,:,:4]
 v=np.exp(-p0*logdet(x)-mom(a,4,p0,1))
 return np.mean(v*pair(x[:,:,:2],w[:,:,4:7],0)*pair(x[:,:,2:4],w[:,:,7:],1))
def tilt(seed,index):
 u=normal(seed,15)
 w=ndtri(u[:,3:]).reshape(-1,4,3)
 x=np.zeros((len(u),4,2))
 x[:,0,0]=np.sqrt(2*gammaincinv(b/2,u[:,0]))
 x[:,0,1]=ndtri(u[:,1])
 x[:,1,1]=np.sqrt(2*gammaincinv((b-1)/2,u[:,2]))
 return np.mean(pair(x,w,index))
for seed in (2026,2027,2028):
 d=direct(seed);t=[tilt(seed+35,j) for j in (0,1)]
 print(seed,d,t,t[0]*t[1]);assert abs(d-t[0]*t[1])<.015
# Exact mixed-power analytic control: center 4-wide, a=5, p0=1/2,
# two rank-one endpoint pairs with each positive determinant power 1.
group=(1+2*F(4,5)+F(4*6,25))/4
assert group**2==F(7921,10000)
print('exact mixed-power normalized moment', group**2)
