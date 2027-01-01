"""Exploratory floating search, not a proof: averaged top-term derivative, arbitrary scalar h."""
import numpy as np
from scipy.special import roots_jacobi,hyp1f1
import json
from pathlib import Path
from functools import lru_cache
@lru_cache(None)
def sphere(N,n):
    # stick-breaking Dirichlet(1/2,...,1/2) quadrature
    ts=np.ones((1,1));ws=np.ones(1)
    rem=np.ones(1)
    vals=[]
    for j in range(N-1):
        a=.5;b=.5*(N-j-1)
        xx,ww=roots_jacobi(n,b-1,a-1);xx=(xx+1)/2;ww=ww/ww.sum()
        vals=[np.repeat(v,n) for v in vals]
        vals.append(np.repeat(rem,n)*np.tile(xx,len(rem)))
        rem=np.repeat(rem,n)*(1-np.tile(xx,len(rem)))
        ws=np.repeat(ws,n)*np.tile(ww,len(ws))
    vals.append(rem)
    return np.stack(vals,axis=1),ws

def score(N,h,x,i,n):
    t,Q=sphere(N,n);w=t@x;ui=x[i]*t[:,i];R=t@(1/x);Rm=R-t[:,i]/x[i]
    Ms=[];coef=1.
    for j in range(4):
        if j:
            coef*= (h-j+1)/(N+2*(j-1))
        Ms.append(coef*hyp1f1(j-h,N/2+j,-w/2) if coef else np.zeros_like(w))
    M,M1,M2,M3=Ms
    if not np.all(np.isfinite(M)) or M.max()==0:return np.nan
    norm=M.max();M,M1,M2,M3=(v/norm for v in Ms)
    A=Q@(M+ui*M1);B=Q@(M1+ui*M2);C=Q@(M2+ui*M3)
    D=Q@(Rm*(M+2*M1)+ui*R*(M1+2*M2))
    # 1-K ratio positive iff quadratic PSD.
    return (A*(D+4*C)-4*B*B)/(A*(abs(D)+4*abs(C))+4*B*B)
def main():
    rng=np.random.default_rng(303012)
    results=[]
    for N in [2,3,4]:
        for h in [.1,.5,1,2,3,4,5,8,16,32,64]:
            n=24 if N<=3 else 10
            if h>=32:n=40 if N<=3 else 14
            minimum=(10,None)
            count=0
            for j in range(120):
                x=np.exp(rng.uniform(-9,9,size=N))
                for i in range(N):
                    val=score(N,h,x,i,n)
                    if np.isfinite(val):
                        count+=1
                        if val<minimum[0]:minimum=(val,[x.tolist(),i])
            rec=dict(N=N,h=h,count=count,min=float(minimum[0]),arg=minimum[1])
            if minimum[1] is not None:
                rec["higher_order_replay"]=float(score(N,h,np.array(minimum[1][0]),minimum[1][1],n+8))
            results.append(rec)
            print(rec,flush=True)
    Path(__file__).with_suffix(".json").write_text(json.dumps(results,indent=2)+"\n")
if __name__=='__main__':main()
