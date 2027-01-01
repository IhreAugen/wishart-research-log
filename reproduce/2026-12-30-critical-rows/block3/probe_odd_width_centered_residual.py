"""Odd r=N=3, one-column + two-column QR. Exact square-free MGF polynomial in
R squared first-column radius and g absolute determinant of remaining 2x2 block.
Random bounded SPD residual fixtures, with all target powers positive integers
by replicating scalar targets. Negative test (not a proof if none found)."""
from fractions import Fraction as F
from itertools import permutations
from collections import defaultdict
import random,json,math
from pathlib import Path

def subparts(mask):
    base=mask & -mask; t=mask
    while t:
        if t&base:yield t
        t=(t-1)&mask
def exp_mask(log):
    out=[F(0)]*len(log);out[0]=F(1)
    for mask in range(1,len(log)):
        out[mask]=sum(log[t]*out[mask^t] for t in subparts(mask))
    return out
def logdet_coeff(M):
    n=len(M);out=[F(0)]*(1<<n)
    for mask in range(1,1<<n):
        ids=[i for i in range(n) if mask>>i&1];a=ids[0];b=ids[1:]
        out[mask]=2**len(ids)*sum(math.prod(M[x][y] for x,y in zip((a,)+p,p+(a,))) for p in permutations(b))
    return out
def delta_coeff(S,a):
    n=len(a);out=[F(0)]*(1<<n)
    for mask in range(1,1<<n):
        ids=[i for i in range(n) if mask>>i&1]
        out[mask]=2**(len(ids)-1)*sum(a[p[0]]*a[p[-1]]*math.prod(S[x][y] for x,y in zip(p,p[1:])) for p in permutations(ids))
    return out
def polynomial(L,C):
    n=len(L[0]);a=L[0];S=[[C[i][j]+sum(L[k][i]*L[k][j] for k in (1,2)) for j in range(n)] for i in range(n)]
    P=logdet_coeff(S);Q=logdet_coeff(C)
    base=[x+y/2 for x,y in zip(P,Q)]
    psi=[-x for x in exp_mask([(y-x)/2 for x,y in zip(P,Q)])];psi[0]=F(0)
    de=delta_coeff(S,a)
    out=[None]*(1<<n);out[0]={(0,0):F(1)}
    for mask in range(1,1<<n):
        v=defaultdict(F)
        for t in subparts(mask):
            for (i,j),c in out[mask^t].items():
                v[i,j]+=c*base[t];v[i+1,j]+=c*de[t];v[i,j+1]+=c*psi[t]
        out[mask]={k:v for k,v in v.items() if v}
    return out[-1]
def R_derivative(P,R,g):
    return sum(i*v*R**(i-1)*g**j for (i,j),v in P.items() if i)
def main():
    rng=random.Random(3642);count=0;neg_coeff=0;bad=None;coefexample=None
    for n,lim in [(3,250),(4,250),(5,250),(6,150),(7,80)]:
        for j in range(lim):
            L=[[rng.randint(-3,3) for _ in range(n)] for _ in range(3)]
            R=[[rng.randint(-3,3) for _ in range(3)] for _ in range(n)]
            eps=rng.choice([F(1),F(1,10),F(1,100)])
            C=[[sum(x*y for x,y in zip(R[i],R[j]))+eps*(i==j) for j in range(n)] for i in range(n)]
            P=polynomial(L,C);count+=1
            if any(i and v<0 for (i,j),v in P.items()):
                neg_coeff+=1
                if coefexample is None:coefexample={"L":L,"C":[[str(v) for v in row] for row in C],"negative_terms":[[i,j,str(v)] for (i,j),v in P.items() if i and v<0]}
            for g in [F(1,100),F(1,10),F(1,2),F(1),F(3),F(10),F(100)]:
                for r in [F(0),F(1,100),F(1,2),F(2),F(10)]:
                    d=R_derivative(P,r,g)
                    if d<0:
                        bad={"L":L,"C":[[str(v) for v in row] for row in C],"R":str(r),"g":str(g),"derivative":str(d),"polynomial":[[i,j,str(v)] for (i,j),v in sorted(P.items())]}
                        break
                if bad:break
            if bad:break
        if bad:break
    out={"tested":count,"negative_R_coefficients_fixtures":neg_coeff,"first_coefficient_failure":coefexample,"first_exact_negative_R_derivative":bad,"scope":"finite SPD fixture search, unit targets, no universal conclusion"}
    Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)
if __name__=="__main__":main()
