"""Exact audit: decomposition vs shape cumulants, and independent determinant-weighted real Gaussian rows."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
from math import comb
from pathlib import Path
import json,random

def gram(M):return [[sum(row[i]*row[j] for row in M) for j in range(len(M[0]))] for i in range(len(M[0]))]
def trprod(A,B):return sum(A[i][j]*B[j][i] for i in range(len(A)) for j in range(len(A)))
def cumul(C,K,n,d):
    B=[[C[i][j]+K[i][j] for j in range(3)] for i in range(3)]
    mu=[n*B[i][i]+d*K[i][i] for i in range(3)]
    val=mu[0]*mu[1]*mu[2]
    for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]:
        val+=mu[i]*(2*n*B[j][k]**2+2*d*(B[j][k]**2-C[j][k]**2))
    val+=8*n*cyc(B)+8*d*(cyc(B)-cyc(C))
    return val

def cyc(A):return A[0][1]*A[1][2]*A[2][0]
def decomp(C,K,n):
    k=[K[i][i] for i in range(3)];p=k[0]*k[1]*k[2]
    H=[[Q(0)]*3 for _ in range(3)];D0=[[Q(0)]*3 for _ in range(3)]
    v=[K[1][2],K[0][2],K[0][1]]
    for i,j,l in [(0,1,2),(1,0,2),(2,0,1)]:
        H[i][i]=k[j]*k[l]
        D0[i][i]=n*n*C[j][j]*C[l][l]+2*n*C[j][l]**2
    for i,j,l in [(0,1,2),(0,2,1),(1,2,0)]:
        H[i][j]=H[j][i]=k[l]*K[i][j]
        D0[i][j]=D0[j][i]=2*n*C[i][j]*C[l][l]+4*C[i][l]*C[j][l]
    W=[[v[i]*v[j] for j in range(3)] for i in range(3)]
    hdiag=sum(C[i][i]*H[i][i] for i in range(3))
    wdiag=sum(C[i][i]*W[i][i] for i in range(3))
    ksum=sum(k[i]*W[i][i] for i in range(3))
    L1=trprod(K,D0)
    L2=4*n*trprod(C,H)+4*trprod(C,W)+(2*n*n-4*n)*hdiag+(2*n-4)*wdiag
    L3=3*n*n*p+4*n*ksum+8*cyc(K)
    c2=2*trprod(C,H)+(n-2)*hdiag+3*n*p+2*ksum
    assert min(L1,L2,L3,c2,p)>=0,(C,K,n,L1,L2,L3,c2,p)
    return (L1+L2+L3,c2,p)

def wick(C,alpha):
    @lru_cache(None)
    def m(a):
        if not any(a):return Q(1)
        i=next(i for i,v in enumerate(a) if v);b=list(a);b[i]-=1
        ans=Q(0)
        for j,v in enumerate(b):
            if v:
                z=b.copy();z[j]-=1;ans+=v*C[i][j]*m(tuple(z))
        return ans
    return m(tuple(alpha))

def direct_det(C,L,alpha):
    # Original first width 2, n=2, whitened first block; full covariance in 5 dims.
    K=gram(L);B=[[C[i][j]+K[i][j] for j in range(3)] for i in range(3)]
    V=[[Q(0)]*5 for _ in range(5)]
    V[0][0]=V[1][1]=Q(1)
    for i in range(2):
        for j in range(3):V[i][j+2]=V[j+2][i]=L[i][j]
    for i in range(3):
        for j in range(3):V[i+2][j+2]=B[i][j]
    nom=den=Q(0)
    for e in range(2*alpha+1):
        coef=(-1)**e*comb(2*alpha,e)
        a0=(2*alpha-e,e);a1=(e,2*alpha-e)
        den+=coef*wick(V,a0+(0,0,0))*wick(V,a1+(0,0,0))
        for z in product((0,2),repeat=3):
            nom+=coef*wick(V,a0+z)*wick(V,a1+tuple(2-i for i in z))
    assert den>0
    return nom/den

rng=random.Random(281226202);q=lambda:Q(rng.randint(-4,4),rng.randint(1,4))
polychecks=wickchecks=0
for i in range(48):
    B=[[q() for j in range(3)] for _ in range(3)];C=gram(B)
    # enforce SPD including cases with large cancellation
    C=[[C[j][k]+(Q(1,100) if j==k else 0) for k in range(3)] for j in range(3)]
    L=[[q() for j in range(3)] for _ in range(2)]
    if i%5==0:L[1]=[Q(0)]*3
    if i%7==0:
        L[0][0]=L[1][0]=Q(0)
    K=gram(L);n=2+i%5
    coeff=decomp(C,K,n)
    for d in (Q(1,10),Q(1),Q(11,3),Q(20)):
        assert cumul(C,K,n,d)==cumul(C,K,n,0)+sum(a*d**(j+1) for j,a in enumerate(coeff))
        polychecks+=1
    if i<12:
        for alpha in (1,2,3):
            assert direct_det(C,L,alpha)==cumul(C,K,2,2*alpha)
            wickchecks+=1
ans=dict(exact_shape_polynomial_comparisons=polychecks,independent_determinant_weighted_wick_comparisons=wickchecks)
print(ans)
Path(__file__).with_name("verify_separation_tilt.json").write_text(json.dumps(ans,indent=2)+'\n')
