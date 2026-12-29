"""Exact independent real-row Wick replay of the 3-target unit-power moment and derivative."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
import random,json
from pathlib import Path

def moment_row(mu,C,alpha):
    @lru_cache(None)
    def m(a):
        if not any(a):return Q(1)
        i=next(i for i,v in enumerate(a) if v)
        b=list(a);b[i]-=1
        ans=mu[i]*m(tuple(b))
        for j,v in enumerate(b):
            if v:
                z=b.copy();z[j]-=1
                ans+=v*C[i][j]*m(tuple(z))
        return ans
    return m(tuple(alpha))

def raw(M,C):
    # Allocate each of the 3 squared coordinates among n real rows.
    n=len(M);val=Q(0)
    for loc in product(range(n),repeat=3):
        p=Q(1)
        for i,row in enumerate(M):
            p*=moment_row(row,C,tuple(2*(i==k) for k in loc))
        val+=p
    return val

def gram(M):return tuple(tuple(sum(row[i]*row[j] for row in M) for j in range(3)) for i in range(3))
def form(C,U,n):
    mu=[n*C[i][i]+U[i][i] for i in range(3)]
    v=mu[0]*mu[1]*mu[2]
    for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]:
        v+=mu[i]*(2*n*C[j][k]**2+4*C[j][k]*U[j][k])
    v+=8*n*C[0][1]*C[1][2]*C[2][0]+8*(C[0][1]*C[1][2]*U[0][2]+C[0][1]*C[0][2]*U[1][2]+C[0][2]*C[1][2]*U[0][1])
    return v

def grad(C,U,n):
    mu=[n*C[i][i]+U[i][i] for i in range(3)]
    D=[[Q(0)]*3 for _ in range(3)]
    for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]:
        D[i][i]=mu[j]*mu[k]+2*n*C[j][k]**2+4*C[j][k]*U[j][k]
    for i,j,k in [(0,1,2),(0,2,1),(1,2,0)]:
        D[i][j]=D[j][i]=2*C[i][j]*mu[k]+4*C[i][k]*C[j][k]
    return D

def quadratic(D,w):return sum(w[i]*D[i][j]*w[j] for i in range(3) for j in range(3))
def add(U,w,t):return tuple(tuple(U[i][j]+t*w[i]*w[j] for j in range(3)) for i in range(3))
def slope_from_vals(ts,ys):
    # Lagrange coefficient of t from the 4-point degree<=3 interpolation
    coef=Q(0)
    for i,ti in enumerate(ts):
        p=[Q(1)]
        for j,tj in enumerate(ts):
            if i==j:continue
            ps=[Q(0)]*(len(p)+1)
            for k,v in enumerate(p):
                ps[k]-=tj*v;ps[k+1]+=v
            p=[v/(ti-tj) for v in ps]
        coef+=ys[i]*p[1]
    return coef

rng=random.Random(28122605)
q=lambda:Q(rng.randint(-4,4),rng.randint(1,4))
rawchecks=slopes=cert=0
minmargin=None
for n in range(1,6):
    for k in range(16):
        # Rational unit vectors via stereographic coordinates; nearly rank-one, mixed sign,
        # zero entries, and singular cases allowed. Unit diagonal is exact.
        B=[]
        for i in range(3):
            a,b=q(),q(); d=1+a*a+b*b
            B.append((2*a/d,2*b/d,(1-a*a-b*b)/d))
        if k%5==0:B=[B[0],B[0],tuple(-t for t in B[0])]
        C=gram(list(zip(*B)))
        M=[tuple(q() for _ in range(3)) for i in range(n)]
        U=gram(M)
        assert raw(M,C)==form(C,U,n)
        rawchecks+=1
        w=tuple(q() for _ in range(3))
        if not any(w):w=(Q(1),0,0)
        if n>=3:
            D=grad(C,U,n); d=quadratic(D,w)
            m=d-(n*(n-2)-1)*sum(i*i for i in w)
            assert m>=0
            cert+=1
            minmargin=m if minmargin is None else min(m,minmargin)
        # Independent derivative coefficient: leave final row centered, then vary it by t^(1/2) w.
        base=M[:-1]+[(Q(0),)*3];U0=gram(base)
        ts=list(map(Q,[0,1,4,9]))
        ys=[raw(base[:-1]+[tuple(i*w0 for w0 in w)],C) for i in range(4)]
        s=slope_from_vals(ts,ys)
        assert s==quadratic(grad(C,U0,n),w)
        slopes+=1
print(dict(rawchecks=rawchecks,slopes=slopes,certificates=cert,minmargin=str(minmargin)))
Path(__file__).with_name('verify_three_unit_power_threshold.json').write_text(json.dumps(dict(rawchecks=rawchecks,slopes=slopes,certificates=cert,minmargin=str(minmargin)),indent=2)+'\n')
