"""Determinant-tilt scale score in critical width (1,3,1,1), N=3.
Singular target residuals, so negative strict score requires continuity transfer.
Small bounded search in prescribed parameter regimes. Not proof of positivity.
"""
import numpy as np
from scipy.special import hyp2f1
from itertools import product
from pathlib import Path
import json
def score(N,p,h1,h2,rho):
    a=N/2+p;lam=rho*rho
    f=hyp2f1(-h1,-h2,a,lam)
    r=(h1*h2/a)*hyp2f1(1-h1,1-h2,a+1,lam)/f
    d1=h1/(2*(a+h1-1))*hyp2f1(1-h1,-h2,a,lam)/f
    d2=h2/(2*(a+h2-1))*hyp2f1(-h1,1-h2,a,lam)/f
    W=np.array([[1,rho],[rho,1]])
    D=np.diag([h1-rho*rho*r,h2-rho*rho*r])+np.array([[0,rho*r],[rho*r,0]])
    A=2*p*np.diag([d1,d2])
    mat=np.block([[p*np.linalg.inv(W)-A,A],[A,D-A]])
    # normalize t by sqrt fixed W and both types by p,h factors to reduce ill-conditioning
    L=np.linalg.cholesky(W)
    T=np.zeros((4,4));T[:2,:2]=L/np.sqrt(p);T[2:,2:]=np.diag(1/np.sqrt([h1,h2]))
    H=T.T@mat@T
    if not np.all(np.isfinite(H)): return None
    val,v=np.linalg.eigh(H)
    return float(val[0]),(T@v[:,0]).tolist()
def main():
    rows=[]
    cases=list(product([.05,.25,1,3,10],[.1,.5,1,2,5,15,40],[.1,.5,1,2,5,15,40],[.05,.2,.45,.7,.9,.97,.995]))
    for N in [2,3,4]:
        negative=[];best=None;count=0
        for p,h1,h2,rho in cases:
            z=score(N,p,h1,h2,rho)
            if z is None:continue
            v,tb=z; count+=1
            f=dict(p=p,h1=h1,h2=h2,rho=rho,value=v,tb=tb)
            if best is None or v<best['value']:best=f
            if v<-1e-7:negative.append(f)
        rows.append(dict(N=N,count=count,negative=len(negative),minimum=best))
        print(rows[-1],flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(rows,indent=2)+'\n')
if __name__=='__main__':main()
