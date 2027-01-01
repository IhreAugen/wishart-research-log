"""Exact Gaussian Wick verification for two non-unit wide powers and projected pair removal."""
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from itertools import product
from pathlib import Path
import json,math
# Row order A1,A2,B1,B2,Z; all entries rational.
C=[[F(0) for _ in range(5)] for j in range(5)]
for i in range(5):C[i][i]=F(1)
for i,j,z in [(0,2,F(1,2)),(1,3,F(1,3)),(1,4,F(1,4)),(3,4,F(-1,5))]:C[i][j]=C[j][i]=z
def add(a,b):
    x=defaultdict(F,a)
    for k,c in b.items():x[k]+=c
    return {k:c for k,c in x.items() if c}
def mul(a,b):
    x=defaultdict(F)
    for k,c in a.items():
        for l,d in b.items():x[tuple(i+j for i,j in zip(k,l))]+=c*d
    return {k:c for k,c in x.items() if c}
def power(a,p):
    R={(0,)*10:F(1)}
    for i in range(p):R=mul(R,a)
    return R
def mono(pairs,coef=1):
    k=[0]*10
    for i,p in pairs:k[i]+=p
    return {tuple(k):F(coef)}
detA=add(mono([(0,1),(6,1)]),mono([(5,1),(1,1)],-1))
detB=add(mono([(2,1),(8,1)]),mono([(7,1),(3,1)],-1))
RZ=add(mono([(4,2)]),mono([(9,2)]))
R1=add(mono([(1,2)]),mono([(6,2)]));R2=add(mono([(3,2)]),mono([(8,2)]))
DOT=add(mono([(1,1),(3,1)]),mono([(6,1),(8,1)]))
@lru_cache(None)
def wick(k):
    if sum(k)%2:return F(0)
    if sum(k)==0:return F(1)
    i=next(i for i in range(5) if k[i]);a=list(k);a[i]-=1
    return sum(a[j]*C[i][j]*wick(tuple(a[k]-(k==j) for k in range(5))) for j in range(5) if a[j])
def mean(P):return sum(v*wick(k[:5])*wick(k[5:]) for k,v in P.items())
def odddouble(n):return math.prod(range(1,n+1,2))
def cond_pair(p,q):
    # raw bivariate centered Gaussian moments of X^(2p) Y^(2q)
    # Variances R1,R2, cross cov rho DOT. Cross pair count j even.
    H={}
    for j in range(0,min(2*p,2*q)+1,2):
        c=math.comb(2*p,j)*math.comb(2*q,j)*math.factorial(j)*odddouble(2*p-j-1)*odddouble(2*q-j-1)*C[0][2]**j
        v=mul(mul(power(R1,p-j//2),power(R2,q-j//2)),power(DOT,j))
        H=add(H,{k:c*w for k,w in v.items()})
    return H
def main():
    out=[]
    for p,q,h in product([1,2,3],[1,2,3],[0,1,2]):
        A=power(detA,2*p);B=power(detB,2*q);Z=power(RZ,h)
        raw=mean(mul(mul(A,B),Z));peeled=mean(mul(cond_pair(p,q),Z));assert raw==peeled
        reduced=odddouble(2*p-1)*odddouble(2*q-1)*mean(mul(mul(power(R1,p),power(R2,q)),Z))
        base=mean(A)*mean(mul(B,Z))
        assert raw>=reduced>=base
        out.append(dict(p=p,q=q,h=h,raw=str(raw),peeled_lower=str(reduced),separated=str(base)))
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print('27 exact raw-vs-conditional Wick identities and two-stage separations passed')
    print(next(x for x in out if (x['p'],x['q'],x['h'])==(2,3,2)))
if __name__=='__main__':main()
