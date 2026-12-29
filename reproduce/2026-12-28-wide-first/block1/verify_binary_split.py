"""Exact rational checks for the two-row complex Taylor certificate.
No numerical roots or simulations are used. Two independent moment routes.
"""
from fractions import Fraction as Q
from math import factorial, comb
from collections import defaultdict
from functools import lru_cache
import random,json
from pathlib import Path

def dirder(P,b):
    out=defaultdict(Q)
    for (i,j),a in P.items():
        if i:out[i-1,j]+=a*i*b[0]
        if j:out[i,j-1]+=a*j*b[1]
    return {k:v for k,v in out.items() if v}

@lru_cache(None)
def polys(p,q,b1,b2):
    P={(p,q):Q(1)};a=P;out=[]
    for r in range(p+q+1):
        b=a
        for s in range(p+q-r+1):
            if not b:break
            out.append((Q(2**(r+s),factorial(r)*factorial(s)),dict(b)))
            b=dirder(b,b2)
        a=dirder(a,b1)
        if not a:break
    return out

def absq(P,U):
    if not P:return Q(0)
    x,y,z=U
    d=sum(next(iter(P)))
    rr=[Q(1),z]
    for k in range(2,d+1):rr.append(2*z*rr[-1]-x*y*rr[-2])
    a={i:v for (i,j),v in P.items()}
    out=Q(0)
    for i,ai in a.items():
        out+=ai*ai*x**i*y**(d-i)
        for j,aj in a.items():
            if i>j:out+=2*ai*aj*x**j*y**(d-i)*rr[i-j]
    assert out>=0, (P,U,out)
    return out

def cert(p,q,B,U):
    b1=(B[0][0],B[1][0]);b2=(B[0][1],B[1][1])
    return sum((c*absq(P,U) for c,P in polys(p,q,b1,b2)),Q(0))

def cov(B):return (sum(a*a for a in B[0]),sum(a*a for a in B[1]),sum(a*b for a,b in zip(B[0],B[1])))
def mean_gram(M):return (sum(r[0]**2 for r in M),sum(r[1]**2 for r in M),sum(r[0]*r[1] for r in M))

def moment_row(a,b,C,i,j):
    # independent real recurrence: E[X^i Y^j]=mu_X E[...] + (i-1) Cxx E[...] + j Cxy E[...].
    xx,yy,xy=C
    @lru_cache(None)
    def m(i,j):
        if i==j==0:return Q(1)
        if i:
            return a*m(i-1,j)+( (i-1)*xx*m(i-2,j) if i>1 else 0)+(j*xy*m(i-1,j-1) if j else 0)
        return b*m(0,j-1)+((j-1)*yy*m(0,j-2) if j>1 else 0)
    return m(i,j)

def raw(p,q,B,M):
    C=cov(B)
    # expand the sum-of-squares powers across independent real rows
    return sum((comb(p,i)*comb(q,j)*moment_row(*M[0],C,2*i,2*j)*moment_row(*M[1],C,2*(p-i),2*(q-j)) for i in range(p+1) for j in range(q+1)),Q(0))

def psd_add(U,w,h=Q(1)):
    return (U[0]+h*w[0]**2,U[1]+h*w[1]**2,U[2]+h*w[0]*w[1])

def sumdiff(fun,U,ws):
    # multi-direction rectangular forward difference; proof predicts >=0, including arbitrary order.
    ans=Q(0)
    for bits in range(1<<len(ws)):
        V=U
        for i,w in enumerate(ws):
            if (bits>>i)&1:V=psd_add(V,w)
        ans+=(-1 if (len(ws)-bits.bit_count())%2 else 1)*fun(V)
    return ans

def fmt(x):return str(x)
def run():
    rng=random.Random(281226)
    rq=lambda:Q(rng.randint(-6,6),rng.randint(1,5))
    exact=0;strict=0;fd=0;highzero=0;records=[]
    # Includes non-unit variances, negative correlation, singular covariance, rank-one/zero means,
    # rational Cholesky and arbitrary full real factors.
    for idx in range(96):
        p=1+idx%6;q=1+(idx//6)%6
        if idx%9==0:B=((Q(1),Q(0)),(Q(-2),Q(0)))
        elif idx%11==0:B=((Q(0),Q(0)),(Q(0),Q(0)))
        else:B=((rq(),rq()),(rq(),rq()))
        M=((rq(),rq()),(rq(),rq()))
        if idx%7==0:M=(M[0],(Q(0),Q(0)))
        if idx%13==0:M=((Q(0),Q(0)),(Q(0),Q(0)))
        U=mean_gram(M)
        f=lambda V:cert(p,q,B,V)
        a=f(U);b=raw(p,q,B,M);assert a==b,(idx,p,q,B,M,a,b)
        exact+=1
        w=(rq(),rq())
        if w==(0,0):w=(Q(1),Q(0))
        r=f(psd_add(U,w))-a
        assert r>=0
        if B[0][0]*B[1][1]-B[0][1]*B[1][0]!=0:
            assert r>0;strict+=1
        for j in range(1,4):
            ws=[(rq(),rq()) for _ in range(j)]
            diff=sumdiff(f,U,ws);assert diff>=0,(idx,j,diff)
            fd+=1
        if idx<4:
            ans=sumdiff(f,U,[(Q(1),Q(0))]*(p+q+1));assert ans==0;highzero+=1
        if idx in (0,1,2,7,13,29,41,65):
            records.append(dict(index=idx,p=p,q=q,B=[[str(x) for x in a] for a in B],M=[[str(x) for x in a] for a in M],U=list(map(str,U)),moment=fmt(a),increase=fmt(r)))
    # General split form check: product of arbitrary real linears in the same two-dimensional target space.
    # Use integer p,q binary monomial as raw tests above; explicit negative/zero derivative controls below.
    assert dirder({(2,0):Q(1)},(Q(0),Q(1)))=={}
    assert dirder({(0,2):Q(1)},(Q(0),Q(1)))=={(0,1):Q(2)}
    return dict(seed=281226,exact_independent_wick=exact,strict_spd_cases=strict,mixed_psd_forward_differences=fd,degree_plus_one_zero=highzero,fixtures=records)
if __name__=='__main__':
    s=run()
    Path(__file__).with_name('verify_binary_split.json').write_text(json.dumps(s,indent=2)+'\n')
    print({k:v for k,v in s.items() if k!='fixtures'})
