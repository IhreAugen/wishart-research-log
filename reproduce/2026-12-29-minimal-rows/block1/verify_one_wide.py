"""Exact independent checks of the affine scalar-target determinant tilt.
Standard library only. No sampling in this script."""
import itertools as it
import math
from fractions import Fraction as F
from collections import defaultdict
import json

def padd(a,b):
    c=a.copy()
    for k,v in b.items():
        c[k]=c.get(k,0)+v
        if not c[k]: del c[k]
    return c
def pprod(a,b):
    c=defaultdict(int)
    for k,v in a.items():
        for l,w in b.items(): c[tuple(x+y for x,y in zip(k,l))]+=v*w
    return {k:v for k,v in c.items() if v}
def ppow(a,n,zero):
    b={zero:1}
    for _ in range(n): b=pprod(b,a)
    return b
def gauss_exact(p):
    out=0
    for k,v in p.items():
        if any(x%2 for x in k):continue
        out+=v*math.prod(math.prod(range(1,x,2)) for x in k)
    return out
def perm_sign(p): return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def rising(a,k):return math.prod(a+i for i in range(k))
def exact_det_moment(n,r,a):
    return math.prod(2**a*rising(F(n-j,2),a) for j in range(r))

def raw_moments(n,r,L,offset,c,p,a):
    zero=(0,)*(n*r)
    def var(i,j):
        q=list(zero); q[i*r+j]=1; return {tuple(q):1}
    det={}
    for rows in it.combinations(range(n),r):
        minor={}
        for perm in it.permutations(range(r)):
            term={zero:perm_sign(perm)}
            for i,j in zip(rows,perm): term=pprod(term,var(i,j))
            minor=padd(minor,term)
        det=padd(det,pprod(minor,minor))
    H={zero:1}
    for k in range(len(p)):
        norm={zero:c[k]} if c[k] else {}
        for i in range(n):
            v={zero:offset[i][k]} if offset[i][k] else {}
            for j in range(r):
                if L[j][k]:
                    v=padd(v,{z:w*L[j][k] for z,w in var(i,j).items()})
            norm=padd(norm,pprod(v,v))
        H=pprod(H,ppow(norm,p[k],zero))
    Da=ppow(det,a,zero)
    ed=gauss_exact(Da)
    assert ed==exact_det_moment(n,r,a)
    eh=gauss_exact(H); edh=gauss_exact(pprod(Da,H))
    assert edh>ed*eh, (n,r,L,offset,c,p,a,edh,ed*eh)
    return F(edh,ed),eh,ed

def cadd(a,b):return (a[0]+b[0],a[1]+b[1])
def cmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def conj(a):return a[0],-a[1]
def cp_mul(a,b):
    c=defaultdict(lambda:(0,0))
    for (i,j),v in a.items():
        for (k,l),w in b.items():
            c[i+k,j+l]=cadd(c[i+k,j+l],cmul(v,w))
    return {k:v for k,v in c.items() if v!=(0,0)}
def helicity_uv(a,b,alpha):
    """Normalized moment of U,V under |U-V|^{2 alpha} tilt.
    T~Exp(2), G~Gamma(1+2alpha,1), independent, random ordering."""
    def tmin(x,y):
        return sum(F(math.comb(y,k)*math.factorial(x+y-k),2**(x+y-k))*rising(1+2*alpha,k) for k in range(y+1))
    return (tmin(a,b)+tmin(b,a))/2

def affine_poly(L,offset,j):
    x,y=L[0][j],L[1][j]
    return {(1,0):(x,-y),(0,1):(x,y),(0,0):(offset[0][j],offset[1][j])}

def phase_moment(L,offset,c,p,alpha):
    out=F(0)
    for ks in it.product(*(range(k+1) for k in p)):
        weight=math.prod(math.comb(k,j)*b**(k-j) for k,j,b in zip(p,ks,c))
        if weight==0: continue
        pol={(0,0):(1,0)}
        for j,k in enumerate(ks):
            for _ in range(k): pol=cp_mul(pol,affine_poly(L,offset,j))
        out+=weight*sum((v[0]**2+v[1]**2)*helicity_uv(*ij,alpha) for ij,v in pol.items())
    return out

def permanent(a):
    return sum(math.prod(a[i][j] for i,j in enumerate(p)) for p in it.permutations(range(len(a))))

def residual_centered_phase(L,C,alpha):
    """Independent proper complex Gaussian residual, unit powers; complex Wick.
    For each choice of residual factors in holomorphic / conjugate products,
    match total degrees and circular phase powers exactly."""
    m=len(C); I=set(range(m)); polys={}
    for k in range(m+1):
        for S in it.combinations(range(m),k):
            T=I-set(S); pol={(0,0):(1,0)}
            for j in T: pol=cp_mul(pol,affine_poly(L,[[0]*m]*2,j))
            polys[S]=pol
    out=(F(0),F(0))
    for S,p in polys.items():
        for T,q in polys.items():
            if len(S)!=len(T):continue
            perm=permanent([[2*C[i][j] for j in T] for i in S])
            for ij in p.keys() & q.keys():
                z=cmul(p[ij],conj(q[ij])); h=perm*helicity_uv(*ij,alpha)
                out=cadd(out, (h*z[0],h*z[1]))
    assert out[1]==0
    return out[0]

def mgf_moment(n,d,B,C):
    """Independent square-free cumulant recursion (tilted central comparison)."""
    m=len(B)
    cumul={}; mom={0:F(1)}
    def cyc(A,S):
        return 2**(len(S)-1)*sum(math.prod(A[i][j] for i,j in zip(p,p[1:]+p[:1])) for t in it.permutations(S[1:]) for p in [(S[0],)+t])
    for mask in range(1,1<<m):
        S=[i for i in range(m) if mask>>i & 1]
        cumul[mask]=(n+d)*cyc(B,S)-d*cyc(C,S)
        t=mask; val=0
        while t:
            if t & (1<<S[0]): val+=cumul[t]*mom[mask^t]
            t=(t-1)&mask
        mom[mask]=val
    return mom[(1<<m)-1]

def main():
    fixtures=[
      (2,2,[[1,-2,1],[2,1,-1]],[[3,-2,1],[-1,3,0]],[0,1,2],[1,2,1],1),
      (2,2,[[2,1],[1,-2]],[[1,-1],[2,1]],[0,0],[2,1],2),
      (2,2,[[1,-2,1],[2,1,-1]],[[3,-2,1],[-1,3,0]],[0,1,2],[1,1,1],2),
      (3,2,[[1,-1,2],[2,1,-1]],[[2,-1,3],[1,0,-2],[-1,2,1]],[1,0,2],[1,1,1],1),
      (3,3,[[1,-1,0],[2,1,1],[0,2,-1]],[[2,-1,3],[1,0,-2],[-1,2,1]],[1,0,2],[1,1,1],1),
      (4,3,[[1,-2],[0,1],[2,1]],[[1,0],[0,2],[-1,2],[1,-2]],[1,0],[1,1],1),
      (4,4,[[1,-1],[0,1],[2,0],[-1,2]],[[1,0],[0,2],[-1,2],[1,-2]],[1,0],[1,1],1),
    ]
    output=[]
    for n,r,L,e,c,p,a in fixtures:
        tilt,base,ed=raw_moments(n,r,L,e,c,p,a)
        unit={"n":n,"r":r,"alpha":a,"exponents":p,"base":str(base),"tilted":str(tilt),"det_moment":str(ed)}
        if n==r==2:
            assert phase_moment(L,e,c,p,F(a))==tilt
            assert phase_moment(L,e,c,p,F(0))==base
            prev=F(base); frac={}
            for b in [F(1,7),F(1,2),F(3,4),F(5,4)]:
                x=phase_moment(L,e,c,p,b)
                assert x>prev
                frac[str(b)]=str(x); prev=x
            unit["fractional_alpha_phase"]=frac
        output.append(unit)
        print(unit,flush=True)
    # General 4-target C fixture from the previous day's failure of coefficientwise log positivity.
    C=[[10*int(i==j)-2 for j in range(4)] for i in range(4)]
    L=[[1]*4,[0]*4]; B=[[C[i][j]+1 for j in range(4)] for i in range(4)]
    vals={}
    for d in [F(0),F(1,3),F(1),F(2),F(3),F(4)]:
        a=d/2
        x=residual_centered_phase(L,C,a)
        y=mgf_moment(2,d,B,C)
        z=111744+15632*d+1004*d*d+36*d**3+d**4
        assert x==y==z,(d,x,y,z)
        vals[str(d)]=str(x)
    assert 2*(B[0][1]**2-C[0][1]**2)==-6
    print("four-target fixture",vals,"negative log increment -6",flush=True)
    # More demanding full-rank load, opposing signs, residual SPD via C=R R^T+I.
    R=[[1,-2,0],[2,1,-1],[-1,0,2],[1,2,1],[0,-1,1]]
    C=[[sum(x*y for x,y in zip(a,b))+int(i==j) for j,b in enumerate(R)] for i,a in enumerate(R)]
    L=[[2,-1,1,0,-2],[-1,2,0,1,1]]
    B=[[C[i][j]+sum(row[i]*row[j] for row in L) for j in range(5)] for i in range(5)]
    more={}
    for d in [F(0),F(2,11),F(1,2),F(2),F(7,2)]:
        x=residual_centered_phase(L,C,d/2); y=mgf_moment(2,d,B,C)
        assert x==y
        more[str(d)]=str(x)
    print("five-target full-rank fixture",more,flush=True)
    data={"raw_exact_affine":output,"four_target":vals,"five_target":more}
    with open("verify_one_wide.json","w") as f:json.dump(data,f,indent=2)

if __name__=="__main__":main()
