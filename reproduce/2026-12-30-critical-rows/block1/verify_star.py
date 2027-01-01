"""Exact 3-row, three-wide full-cross-rank star model with nonunit powers.
All integer covariances; independent Gaussian mode blocks. Direct raw Wick on three
Gram-determinant polynomials, independently compare both peeled lower and separation.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import permutations,product,combinations
from pathlib import Path
import json,math
# Row group covariance matrices, after scale 6; A=[a1,a2,a3], B=[b1,b2], C=[c1,c2].
C1=((6,3),(3,6));C2=((6,-2),(-2,6));C3=((6,2,1),(2,6,-1),(1,-1,6))
Cs=(C1,C2,C3)
def mul(P,Q):
    D=defaultdict(int)
    for a,x in P.items():
        for b,y in Q.items():D[tuple(i+j for i,j in zip(a,b))]+=x*y
    return {k:v for k,v in D.items() if v}
def power(P,k):
    r={(0,)*len(next(iter(P))):1}
    for _ in range(k):r=mul(r,P)
    return r
def detp(rows,d):
    o=defaultdict(int)
    for p in permutations(range(d)):
        s=(-1)**sum(p[i]>p[j] for i in range(d) for j in range(i+1,d))
        a=[0]*(3*d)
        for i,j in zip(rows,p):a[i*d+j]=1
        o[tuple(a)]+=s
    return dict(o)
def gram(d):
    o=defaultdict(int)
    for rs in combinations(range(3),d):
        for k,v in power(detp(rs,d),2).items():o[k]+=v
    return {k:v for k,v in o.items() if v}
@lru_cache(None)
def wick(group,a):
    if sum(a)%2:return 0
    if sum(a)==0:return 1
    i=next(i for i in range(len(a)) if a[i]);b=list(a);b[i]-=1
    return sum(b[j]*Cs[group][i][j]*wick(group,tuple(b[k]-(k==j) for k in range(len(a)))) for j in range(len(b)) if b[j])
def cols(k,d):return tuple(tuple(k[i*d+j] for i in range(3)) for j in range(d))
@lru_cache(None)
def pair_mode(group,a,b):
    return math.prod(wick(group,(x,y)) for x,y in zip(a,b))
@lru_cache(None)
def triple_mode(a,b,c):
    return math.prod(wick(2,z) for z in zip(a,b,c))
def prep(P,d):return [(cols(k,d),v) for k,v in P.items()]
def direct(p,q,h):
    A=prep(power(gram(3),p),3);B=prep(power(gram(2),q),2);C=prep(power(gram(2),h),2)
    out=0
    for (a1,a2,a3),va in A:
        bw=[(b2,vb*U) for (b1,b2),vb in B if (U:=pair_mode(0,a1,b1))]
        cw=[(c2,vc*V) for (c1,c2),vc in C if (V:=pair_mode(1,a2,c1))]
        total=0
        for b2,vb in bw:
            for c2,vc in cw:total+=vb*vc*triple_mode(a3,b2,c2)
        out+=va*total
    return out,[len(A),len(B),len(C)]
def gamma(n,p):return 6**p*math.prod(n+2*i for i in range(p))
def factor(m,p):return math.prod(gamma(3-i,p) for i in range(m))
def scalar_monomials(p):
    # (x1²+x2²+x3²)^p
    return [((2*i,2*j,2*(p-i-j)),math.factorial(p)//(math.factorial(i)*math.factorial(j)*math.factorial(p-i-j))) for i in range(p+1) for j in range(p-i+1)]
def scalar(p,q,h):
    return sum(a*b*c*triple_mode(i,j,k) for (i,a),(j,b),(k,c) in product(scalar_monomials(p),scalar_monomials(q),scalar_monomials(h)))
def main():
    out=[]
    for p,q,h in [(1,1,1),(2,1,2),(2,2,2)]:
        val,terms=direct(p,q,h);leaf,lt=direct(0,q,h)
        assert leaf==gamma(2,q)*gamma(2,h)*scalar(0,q,h)
        lower=gamma(1,p)*gamma(2,p)*gamma(2,q)*gamma(2,h)*scalar(p,q,h)
        base=factor(3,p)*leaf
        assert val>=lower>=base
        assert leaf>=factor(2,q)*factor(2,h)
        out.append(dict(powers=[p,q,h],term_counts=terms,raw=str(val),paired_lower=str(lower),first_separated=str(base),remaining_pair=str(leaf)))
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
if __name__=='__main__':main()
