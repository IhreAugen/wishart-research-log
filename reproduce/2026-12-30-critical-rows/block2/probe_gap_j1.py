"""Numerical reconnaissance, not proof: derivative matrix for the saturated shared-column coefficient.
t is formal MGF variable for half squared scalar length. Orthogonal basis isolates rank-one term.
"""
import numpy as np,json
from pathlib import Path
def run():
  rhos=np.unique(np.r_[np.geomspace(1e-8,.1,26),np.linspace(.1,.9,17),1-np.geomspace(1e-8,.1,26)])
  gs=np.geomspace(1e-5,1e3,61)
  R,G=np.meshgrid(rhos,gs,indexing='ij');r=R.ravel();g=G.ravel();tau=1-r;nmax=100
  w=np.zeros((nmax+1,len(r)));K=w.copy();E=w.copy();F=w.copy();J=w.copy();B=w.copy();C=w.copy();V=w.copy();V2=w.copy();WE=w.copy();VW=w.copy();VWE=w.copy();KV=w.copy()
  K[0]=E[0]=1;F[0]=2*g;J[0]=1;KV[0]=1
  out=[];minimum=(1,None)
  for n in range(1,nmax+1):
    w[n]=(tau*r**(n-1)+sum(w[i]*w[n-i] for i in range(1,n)))/2
    E[n]=g*sum(i*w[i]*E[n-i] for i in range(1,n+1))/n
    K[n]=sum(((1+r**i)/2+g*i*w[i])*K[n-i] for i in range(1,n+1))/n
    B[n]=sum(w[i]*K[n-i] for i in range(1,n+1))
    WE[n]=sum(w[i]*E[n-i] for i in range(1,n+1))
    VW[n]=WE[n]+r*VW[n-1];VWE[n]=VW[n]+r*VWE[n-1]
    KV[n]=K[n]+r*KV[n-1]
    J[n]=KV[n]+g*VWE[n]
    F[n]=g*(2*K[n]+g*B[n])
    V[n]=F[n-1]+r*V[n-1]
    C[n]=V[n-1]+r*C[n-1]
    aa=J[n]+r*tau*C[n];cc=F[n];ee=np.sqrt(r*tau)*V[n]
    rat=1-(ee/np.sqrt(aa)/np.sqrt(cc))**2
    j=np.nanargmin(rat);z=float(rat[j]);rec=dict(h=n,min_ratio=z,rho=float(r[j]),g=float(g[j]))
    out.append(rec)
    if z<minimum[0]:minimum=(z,rec)
    if n%10==0 or z<0:print(rec,flush=True)
  obj=dict(nmax=nmax,grid=len(r),overall=minimum[1],rows=out,warning='floating reconnaissance only')
  Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n')
  print('overall',minimum)
if __name__=='__main__':run()
