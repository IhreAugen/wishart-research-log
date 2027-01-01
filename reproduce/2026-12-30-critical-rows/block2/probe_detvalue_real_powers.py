"""Numerical GIG determinant-value reconnaissance for arbitrary real h; never a proof."""
from functools import lru_cache
from scipy.special import roots_hermitenorm,hyp1f1
import numpy as np,json
from pathlib import Path
@lru_cache(None)
def nodes(n):
    x,q=roots_hermitenorm(n);return x,q/np.sqrt(2*np.pi)
def score(h,g,Z,n):
    x,q=nodes(n);d=np.sqrt(x*x+4*g)
    # stable positive y=(x+d)/2
    y=np.where(x>=0,(x+d)/2,2*g/(d-x))
    s=y*y;w=Z*s;W=2*y/d;V=2-W;Wg=-2*x/(d*d*d)
    M=[]
    c=1.
    for j in range(4):
        if j:c*= (h-j+1)/(2*j)
        M.append(c*hyp1f1(j-h,1+j,-w/2) if c else np.zeros_like(w))
    if not all(np.all(np.isfinite(v)) for v in M):return np.nan
    norm=np.max(M[0]);M0,M1,M2,M3=[v/norm for v in M]
    def P(f):return q@(W*f)
    def Pg(f,f1):return q@(Wg*f+W*W*Z*f1)
    def Qg(f,f1):return q@(-Wg*f+V*W*Z*f1)
    A=2*g*P(M0)+g*g*Pg(M0,M1)
    B=2*g*P(M1)+g*g*Pg(M1,M2)
    C=2*g*P(M2)+g*g*Pg(M2,M3)
    G=M0+2*M1;G1=M1+2*M2
    D=P(G)+g*Qg(G,G1)
    det=A*(D+4*Z*C)-4*Z*B*B
    return det/(abs(A)*(abs(D)+4*Z*abs(C))+4*Z*B*B)
def main():
    rng=np.random.default_rng(303012)
    rows=[]
    for h in [.05,.1,.25,.5,.75,1,1.5,2.5,3.5,4.5,8.5,16.5,32.5,64.5]:
        minimum=(10,None);count=0
        for _ in range(500):
            g,Z=np.exp(rng.uniform(-9,7,2));v=score(h,g,Z,160)
            if np.isfinite(v):
                count+=1
                if v<minimum[0]:minimum=(v,(g,Z))
        g,Z=minimum[1];rec=dict(h=h,count=count,min=float(minimum[0]),g=float(g),Z=float(Z),replay320=float(score(h,g,Z,320)),replay640=float(score(h,g,Z,640)))
        rows.append(rec);print(rec,flush=True)
    Path(__file__).with_suffix(".json").write_text(json.dumps(rows,indent=2)+"\n")
if __name__=="__main__":main()
