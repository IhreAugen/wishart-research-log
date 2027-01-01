"""Exact finite checks of paired QR determinant-value order. No sampling or float.
Phase moments at fixed pair determinants, independent original real Gaussian Wick
with integer determinant tilts, and a full square Gaussian-to-block-QR replay."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product, permutations
from pathlib import Path
from functools import lru_cache
import math,json

def add(a,b):
    d=a.copy()
    for k,v in b.items():d[k]=d.get(k,0)+v
    return {k:v for k,v in d.items() if v}
def mul(a,b):
    d=defaultdict(int)
    for k,v in a.items():
        for l,w in b.items():d[tuple(x+y for x,y in zip(k,l))]+=v*w
    return {k:v for k,v in d.items() if v}
def powp(a,n,z):
    d={z:1}
    for _ in range(n):d=mul(d,a)
    return d
def scale(a,v):return {k:c*v for k,c in a.items() if c*v}
@lru_cache(None)
def gauss_moment(n):return 0 if n%2 else math.prod(range(1,n,2))
def gauss(a):return sum(v*math.prod(gauss_moment(e) for e in k) for k,v in a.items())
def rising(a,n):return math.prod(a+i for i in range(n))
def var(z,i):
    q=list(z);q[i]=1
    return {tuple(q):1}
def compositions(n,k):
    if k==1:
        yield (n,)
    else:
        for v in range(n+1):
            for row in compositions(n-v,k-1):yield (v,)+row
def multinomial(n,a):return math.factorial(n)//math.prod(math.factorial(v) for v in a)
def cmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cprod(a,b):
    d=defaultdict(lambda:(0,0))
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            q=(i+k,j+l);m=cmul(v,w);d[q]=(d[q][0]+m[0],d[q][1]+m[1])
    return {k:v for k,v in d.items() if v!=(0,0)}
@lru_cache(None)
def gap_poly(a,b):
    """E[U^a V^b | |U-V|=g], U,V iid Exp(1) before det tilt."""
    d=defaultdict(F)
    for x,y in [(a,b),(b,a)]:
        for k in range(y+1):
            d[k]+=F(math.comb(y,k)*math.factorial(x+y-k),2**(x+y-k+1))
    return dict(d)
def phase_block(L,e,p):
    pol={(0,0):(1,0)}
    for j,n in enumerate(p):
        a,b=L[0][j],L[1][j];q={(1,0):(a,-b),(0,1):(a,b),(0,0):(e[0][j],e[1][j])}
        for _ in range(n):pol=cprod(pol,q)
    d=defaultdict(F)
    for (a,b),(x,y) in pol.items():
        for k,v in gap_poly(a,b).items():d[k]+=(x*x+y*y)*v
    return dict(d)
def fixed_offsets(L,e,off):
    r=len(L);nt=len(L[0])
    return [[e[i][j]+sum(off[i][k]*L[k][j] for k in range(r)) for j in range(nt)] for i in range(r)]
def conditional_poly(L,e,c,p,off):
    r=len(L);b=r//2;nt=len(p);ee=fixed_offsets(L,e,off)
    out=defaultdict(F)
    for choices in product(*(compositions(n,b+1) for n in p)):
        weight=math.prod(multinomial(n,vec)*c[j]**vec[0] for j,(n,vec) in enumerate(zip(p,choices)))
        if not weight:continue
        q=[]
        for i in range(b):
            q.append(phase_block(L[2*i:2*i+2],ee[2*i:2*i+2],[vec[i+1] for vec in choices]))
        for entries in product(*(v.items() for v in q)):
            out[tuple(k for k,_ in entries)]+=weight*math.prod(v for _,v in entries)
    return {k:v for k,v in out.items() if v}
def eval_gamma(poly,N,r,alpha):
    return sum(v*math.prod(rising(N-2*i-1+2*alpha,n) for i,n in enumerate(k)) for k,v in poly.items())
def block_raw(N,L,e,c,p,alpha,off=None,random_off=False):
    r=len(L);b=r//2
    # Real variables: independent 2x2 diagonal block entries and optionally upper offdiagonal entries.
    pairs=[(i,j) for i in range(r) for j in range(r) if i//2==j//2 or (random_off and i//2<j//2)]
    z=(0,)*len(pairs);idx={x:i for i,x in enumerate(pairs)}
    def entry(i,j):
        if (i,j) in idx:return var(z,idx[(i,j)])
        return {z:off[i][j]} if off and off[i][j] else {}
    H={z:1}
    for t,n in enumerate(p):
        norm={z:c[t]} if c[t] else {}
        for i in range(r):
            v={z:e[i][t]} if e[i][t] else {}
            for j in range(r):
                if L[j][t]:v=add(v,scale(entry(i,j),L[j][t]))
            norm=add(norm,mul(v,v))
        H=mul(H,powp(norm,n,z))
    W={z:1}
    for i in range(b):
        j=2*i
        det=add(mul(entry(j,j),entry(j+1,j+1)),scale(mul(entry(j,j+1),entry(j+1,j)),-1))
        beta=(N-2*i-2)//2+alpha
        assert 2*(beta-alpha)==N-2*i-2
        W=mul(W,powp(det,2*beta,z))
    return F(gauss(mul(H,W)),gauss(W))
def raw_square(N,L,c,p,alpha):
    r=N;z=(0,)*(r*r)
    def entry(i,j):return var(z,i*r+j)
    H={z:1}
    for j,n in enumerate(p):
        norm={z:c[j]} if c[j] else {}
        for i in range(r):
            v={}
            for k in range(r):
                if L[k][j]:v=add(v,scale(entry(i,k),L[k][j]))
            norm=add(norm,mul(v,v))
        H=mul(H,powp(norm,n,z))
    det={}
    for perm in permutations(range(r)):
        s=(-1)**sum(perm[i]>perm[j] for i in range(r) for j in range(i+1,r))
        q={z:s}
        for i,j in enumerate(perm):q=mul(q,entry(i,j))
        det=add(det,q)
    W=powp(det,2*alpha,z)
    return F(gauss(mul(H,W)),gauss(W))
def main():
    fixtures=[
        ([[1,-2],[2,1],[-1,1],[1,3]],[[1,0],[-1,1],[2,-1],[0,2]],[1,2],[1,2],
         [[0,0,1,-2],[0,0,1,0],[0,0,0,0],[0,0,0,0]]),
        ([[2,1],[1,-2],[-1,3],[2,1]],[[0,1],[1,-1],[-1,0],[2,2]],[0,1],[2,1],
         [[0,0,2,1],[0,0,-1,1],[0,0,0,0],[0,0,0,0]]),
        ([[1,-1],[0,2],[2,1],[-1,1],[1,-2],[2,0]],[[1,0],[0,1],[-1,2],[2,-1],[1,-1],[0,2]],[1,0],[1,1],
         [[0,0,1,2,-1,1],[0,0,-1,0,2,1],[0,0,0,0,1,-1],[0,0,0,0,0,1],[0,0,0,0,0,0],[0,0,0,0,0,0]])
    ]
    out=[]
    for L,e,c,p,off in fixtures:
        r=len(L)
        poly=conditional_poly(L,e,c,p,off)
        assert poly and min(poly.values())>0
        assert all(any(k[i]>0 and v>0 for k,v in poly.items()) for i in range(r//2))
        record={"r":r,"powers":p,"polynomial_positive_terms":len(poly),
          "polynomial":[{"powers":k,"value":str(v)} for k,v in sorted(poly.items())],"replays":[]}
        for N in [r,r+2]:
            prev=None
            for a in [F(0),F(1,3),F(1),F(3,2),F(2)]:
                y=eval_gamma(poly,N,r,a)
                if prev is not None:assert y>prev
                prev=y
                row={"N":N,"alpha":str(a),"value":str(y),"raw_real_wick":False}
                if a.denominator==1 and (r==4 or a==0 and N==r):
                    # integer weights in every diagonal block
                    q=block_raw(N,L,e,c,p,int(a),off)
                    assert q==y,(r,N,a,q,y)
                    row["raw_real_wick"]=True
                record["replays"].append(row)
        out.append(record)
    # Full original square A vs the independent randomized paired-block QR
    # with random offdiagonal Gaussian; centered row norms are Q-invariant.
    L=[[1,-1],[0,1],[2,0],[-1,2]];c=[1,0];p=[1,1];e=[[0,0] for _ in L]
    full=[]
    for a in [0,1]:
        x=raw_square(4,L,c,p,a);y=block_raw(4,L,e,c,p,a,random_off=True)
        assert x==y,(a,x,y)
        full.append({"r":4,"alpha":a,"moment":str(x)})
    res={"fixed_fixtures":out,"full_original_vs_blockQR":full}
    Path(__file__).with_suffix(".json").write_text(json.dumps(res,indent=2)+"\n")
    print("exact fixed-block real Wick replays",sum(v["raw_real_wick"] for row in out for v in row["replays"]),"; full original square comparisons",len(full),"; positive polynomial terms",[v["polynomial_positive_terms"] for v in out])
if __name__=="__main__":main()
