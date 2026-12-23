import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri
n=3;m=5;N=n*m
p,q=2/3,3/2
P=p+q; D=2*(3*p+2*q)
g=np.array([0.,0.,1.,0.,.8])
E=np.outer(np.array([1.,0.,0.]),g)
R0=np.eye(m);R0[0,3]=R0[3,0]=.6
# R1 not claimed to be within analytically guaranteed radius
R1=R0.copy(); R1[2,4]=R1[4,2]=.07;R1[0,4]=R1[4,0]=-.04;R1[2,3]=R1[3,2]=.05
ts=np.array([.05,.25,1.,4.,20.,100.])
def pieces(u):
 a,b,c,d,e=[u[:,:,i] for i in range(5)]
 A0=np.einsum('ij,ij->i',np.cross(a,b),c)
 A1=np.cross(a,b)[:,0]*g[2]
 B0=np.cross(d,e)
 B1=np.cross(d,np.broadcast_to(np.array([g[4],0.,0.]),d.shape))
 return A0,A1,B0,B1
def values(parts,t):
 A0,A1,B0,B1=parts
 A=A0+t*A1;B=B0+t*B1
 B2=np.einsum('ij,ij->i',B,B)
 F=np.abs(A)**(2*p)*B2**q
 # for these powers direct path derivative locally integrable.
 dF=2*p*np.sign(A)*np.abs(A)**(2*p-1)*A1*B2**q + 2*q*np.abs(A)**(2*p)*B2**(q-1)*np.einsum('ij,ij->i',B,B1)
 return F,dF
def run(R):
 chol=np.linalg.cholesky(R)
 out=[];lim=[]
 for j in range(8):
  rng=qmc.Sobol(d=N,scramble=True,seed=3100+j)
  z=ndtri(rng.random_base2(16)).reshape(-1,n,m)
  # pair u and -u for evenness
  z=np.concatenate([z,-z],axis=0)
  U=z@chol.T; Q=np.einsum('ijk,ijk->i',z,z)
  parts=pieces(U); A0,A1,B0,B1=parts
  lead=np.abs(A1)**(2*p)*np.einsum('ij,ij->i',B1,B1)**q
  lim.append([2*P*lead.mean(),((D+N-Q)*lead).mean()])
  rows=[]
  for t in ts:
   F,dF=values(parts,t)
   norm=t*(1+t*t)**(P-1)
   direct=dF.mean()/norm
   dilation=((D+N-Q)*F).mean()/t/norm
   # variance reduction since E[(D+N-Q)F(U)]=0 at t=0
   F0,_=values(parts,0.0)
   corrected=((D+N-Q)*(F-F0)).mean()/t/norm
   rows.append([direct,dilation,corrected])
  out.append(rows)
 out=np.asarray(out); lim=np.asarray(lim)
 print('eigmin',np.linalg.eigvalsh(R).min(), 'limit direct, score',lim.mean(0), 'SE',lim.std(0,ddof=1)/np.sqrt(len(lim)))
 for i,t in enumerate(ts):
  print('t',t,'norm deriv direct/dilation/centered',out.mean(0)[i], 'SE',out.std(0,ddof=1)[i]/np.sqrt(len(out)))
  diff=out[:,i,2]-out[:,i,0]; print('paired difference',diff.mean(),'SE',diff.std(ddof=1)/np.sqrt(len(diff)))
for R in [R0,R1]: run(R)

