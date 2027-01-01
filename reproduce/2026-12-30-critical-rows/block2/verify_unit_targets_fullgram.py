"""Independently check the exact subset polynomial for unit wide + scalar targets.
Raw real Gaussian Wick for actual means vs Schur subset formula; rank-one increments
in conditioning Gram across the asserted threshold and explicit negative small-row fixtures.
"""
from fractions import Fraction as F
from functools import lru_cache
import sympy as S
from collections import defaultdict
from itertools import permutations,combinations
from pathlib import Path
import json,math,random
def add(P,Q):
    R=defaultdict(F,P)
    for k,v in Q.items():R[k]+=v
    return {k:v for k,v in R.items() if v}
def mul(P,Q):
    R=defaultdict(F)
    for a,v in P.items():
        for b,w in Q.items():R[tuple(i+j for i,j in zip(a,b))]+=v*w
    return {k:v for k,v in R.items() if v}
def scale(P,s):return {k:v*s for k,v in P.items()}
def raw(M,rho,h=1):
    N=len(M);k=len(M[0])-1;d=k+1;n=N*d;zero=(0,)*n
    P=[]
    for i in range(N):
        row=[]
        for j in range(d):
            a=[0]*n;a[i*d+j]=1
            row.append({tuple(a):F(1),zero:M[i][j]})
        P.append(row)
    Z={}
    for i in range(N):Z=add(Z,mul(P[i][k],P[i][k]))
    Z0=Z
    for _ in range(1,h):Z=mul(Z,Z0)
    @lru_cache(None)
    def wick(a):
        if sum(a)%2:return F(0)
        if not sum(a):return F(1)
        i=next(i for i in range(d) if a[i]);b=list(a);b[i]-=1
        return sum(b[j]*((1 if i==j else rho if {i,j}=={k-1,k} else 0))*wick(tuple(b[t]-(t==j) for t in range(d))) for j in range(d) if b[j])
    def mean(P):return sum(v*math.prod(wick(z[i*d:(i+1)*d]) for i in range(N)) for z,v in P.items())
    total=F(0)
    for rows in combinations(range(N),k):
        q={}
        for p in permutations(range(k)):
            s=(-1)**sum(p[i]>p[j] for i in range(k) for j in range(i+1,k))
            R={zero:F(s)}
            for i,j in zip(rows,p):R=mul(R,P[i][j])
            q=add(q,R)
        total+=mean(mul(mul(q,q),Z))
    return S.Rational(total.numerator,total.denominator)
def subset(N,T,rho):
    k=T.rows-1;w=T[k,k];ans=0
    for j in range(k):
        m=N-j;c=math.prod(range(N-k+1,m))
        for I in combinations(range(k-1),j):
            if j:
                X=T.extract(I,I);D=X.det()
                if D==0:continue
                U=T.extract(I,[k-1,k]);Q=T.extract([k-1,k],[k-1,k])-U.T*X.inv()*U
            else:D=1;Q=T.extract([k-1,k],[k-1,k])
            B=(N+w)*(m+Q[0,0])+2*rho*rho*m+4*rho*Q[0,1]
            ans+=c*D*B
    return S.factor(ans)
def main():
    rng=random.Random(3012302);checks=0;incr=0
    for N,k in [(2,1),(2,2),(3,2),(3,3),(4,2),(4,3),(5,3)]:
        for r in [1,min(N,k+1)]:
            for _ in range(2):
                X=S.Matrix([[S.Rational(rng.randint(-3,3),2) for j in range(k+1)] for i in range(r)])
                M=X.col_join(S.zeros(N-r,k+1));T=M.T*M;rho=S.Rational(rng.choice([-9,-5,0,5,9]),10)
                a=raw([[F(str(z)) for z in row] for row in M.tolist()],F(str(rho)))
                b=subset(N,T,rho);assert a==b,(N,k,r,a,b)
                checks+=1
    for N in range(1,7):
        for k in range(1,N+1):
            for r in range(1,N+1):
                if N==k==r and N<=3:continue
                for _ in range(4):
                    A=S.Matrix([[S.Rational(rng.randint(-3,3),2) for j in range(k+1)] for i in range(r)])
                    U=S.Matrix([rng.randint(-3,3) for _ in range(r)])
                    T=A.T*A;w=A.T*U;rho=S.Rational(rng.choice([-9,-5,0,5,9]),10)
                    assert subset(N,T+w*w.T,rho)>=subset(N,T,rho),(N,k,r,T,w,rho)
                    incr+=1
    neg=[]
    for N,L in [(1,1),(2,4),(3,10)]:
        H,J=(1,1) if N==1 else (L*L+2,L*L+1) if N==2 else (L**4+4*L*L+6,L**4+2*L*L+2)
        a,b=S.Rational(1,100),S.Rational(2,100)
        f=lambda x: H*(N+2*S.Rational(81,100))+x*(S.Rational(81,25)*H+(N-S.Rational(162,25))*J)+S.Rational(81,25)*J*x*x
        f2=lambda x: subset(N,mean_gram(N,L,x),S.Rational(9,10))
        assert f2(a)==f(a) and f2(b)==f(b) and f(b)<f(a)
        neg.append(dict(N=N,L=L,x0=str(a),x1=str(b),difference=str(f(b)-f(a)),value0=str(f(a)),value1=str(f(b))))
    obj=dict(raw_wick_matches=checks,rank_one_increments=incr,negative_examples=neg)
    Path(__file__).with_suffix('.json').write_text(json.dumps(obj,indent=2)+'\n');print(obj)
def mean_gram(N,L,x):
    T=S.zeros(N+1,N+1)
    for i in range(N-1):T[i,i]=L*L
    T[N-1,N-1]=x;T[N,N]=S.Rational(81,25)*x;T[N,N-1]=T[N-1,N]=-S.Rational(9,5)*x
    return T
if __name__=='__main__':main()
