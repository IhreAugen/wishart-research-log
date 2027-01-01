"""Discovery-only test: narrower target squared, wider positive real p.
Derivative w.r.t. squared inactive loading a0, at normalized total ||u||²=1.
"""
from math import prod
import numpy as np
rng=np.random.default_rng(20270101)
def M(p):return np.array([[1,2*p/3,p*(14*p+11)/15],[2*p/3,4*p*(p-1)/15,2*p*(p-1)*(2*p+1)/15],[p*(14*p+11)/15,2*p*(p-1)*(2*p+1)/15,p*(p-1)*(4*p*p-1)/30]])
def derivative_poly(p,rho,u,v):
 a,b=rho*rho;u1,u2,u3=u;v1,v2=v;B=v@v;A=u@u;assert abs(A-1)<1e-10
 a0=u3*u3;r=b*v1*v1+a*v2*v2;K=r-(rho[1]*v1*u2-rho[0]*v2*u1)**2
 W=np.array([1,a+b,a*b]);L=np.array([B,B+r,r])
 Y=np.array([1+B,b*(u1*u1+v1*v1)+a*(u2*u2+v2*v2)+2*rho[0]*u1*v1+2*rho[1]*u2*v2+a0*(a+b),2*rho[0]*b*u1*v1+2*rho[1]*a*u2*v2+a0*a*b])
 Z=np.array([B,B+K,K])
 U=[W,Y,Z];F=[W,L];MM=M(p)
 Q=np.zeros(5);J=np.zeros(4)
 for i,A in enumerate(U):
  for j,B in enumerate(U):Q[i+j]+=A@MM@B
  for j,B in enumerate(F):J[i+j]+=A@MM@B
 R=(p-2)*Q+2*np.r_[J,0]+2*np.r_[0,J]
 return R
def zcoef(p,n):
 gamma=p-3;h=1.5+gamma
 T=[h]+[prod(n-j for j in range(i))/prod(h+1+j for j in range(i-1)) if n>=i else 0. for i in range(1,6)]
 return np.array([(gamma+j)*T[j]+j*T[j-1] for j in range(1,6)])
def main():
 out=[]
 for p in [.6,.9,1,1.25,1.5,2,2.5,3,4,5,7,10,20,100]:
  ns=[1,2,3,4,5,6,7,8,10,15,20,30,50,100,200,500,1000]
  zz=np.array([zcoef(p,n) for n in ns])
  mn=1e100;worst=None
  for i in range(2000):
   rho=rng.choice([0,.2,.6,.95,.999999],2)
   u=rng.normal(size=3);u/=np.linalg.norm(u)
   v=rng.normal(size=2)*10**rng.uniform(-2,2)
   if i<300:v=-u[:2]*10**rng.uniform(-2,2)
   R=derivative_poly(p,rho,u,v)
   vals=zz@R
   rat=vals / np.maximum(np.abs(zz)@np.abs(R),1e-100)
   idx=int(np.argmin(rat))
   if rat[idx]<mn:mn=rat[idx];worst=dict(rho=rho.tolist(),u=u.tolist(),v=v.tolist(),n=ns[idx],R=R.tolist(),value=float(vals[idx]))
  print(p,mn,worst,flush=True)
if __name__=='__main__':main()
