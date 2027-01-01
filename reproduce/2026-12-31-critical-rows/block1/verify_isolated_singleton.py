"""Exact integer replay of singleton isolation and shifted wide determinant.

Independent routes: raw original Gaussian row Wick expansion of
det(A)^2q * H; tilted Bartlett row expansion of H. No numerical samples.
Also audits grouped row-minor identity and explicit failure controls.
"""
from collections import defaultdict
from itertools import combinations, permutations, product
from functools import lru_cache
from fractions import Fraction
from math import comb, prod
import random, json
from pathlib import Path

N=3
def sgn(p): return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def mul(P,Q):
    D=defaultdict(int)
    for a,c in P.items():
        for b,d in Q.items():
            D[tuple(tuple(sorted(x+y)) for x,y in zip(a,b))]+=c*d
    return {a:c for a,c in D.items() if c}
one={tuple(() for _ in range(N)):1}
def plus(*Ps):
    D=defaultdict(int)
    for P in Ps:
        for a,c in P.items():D[a]+=c
    return {a:c for a,c in D.items() if c}
def cp(c):return {next(iter(one)):c} if c else {}
def var(i,j):return {tuple((j,) if r==i else () for r in range(N)):1}
def power(P,q):
    Q=one
    for _ in range(q): Q=mul(Q,P)
    return Q
def det(rows):
    return plus(*[{a:c*sgn(p) for a,c in prodpoly([row[j] for row,j in zip(rows,p)]).items()}
                  for p in permutations(range(len(rows)))])
def prodpoly(Ps):
    P=one
    for Q in Ps:P=mul(P,Q)
    return P
def gram_det(cols,extra=()):
    rows=[[var(i,j) for j in cols] for i in range(N)]
    rows += [[cp(c) for c in row] for row in extra]
    return plus(*(power(det([rows[i] for i in ix]),2) for ix in combinations(range(len(rows)),len(cols))))
def norm2(j,c=0):return plus(cp(c),*(power(var(i,j),2) for i in range(N)))
def wick_func(V):
    @lru_cache(None)
    def moment(t):
        if not t:return 1
        if len(t)%2:return 0
        a=t[0]
        return sum(V[a][b]*moment(t[1:i]+t[i+1:]) for i,b in enumerate(t[1:],1))
    return moment
def cov_from_loading(L,C):
    s=len(C)
    return tuple(tuple((int(i==j) if i<N and j<N
        else L[i][j-N] if i<N else L[j][i-N] if j<N
        else C[i-N][j-N]+sum(R[i-N]*R[j-N] for R in L))
        for j in range(N+s)) for i in range(N+s))
def expected(P,fs):
    return sum(c*prod(f(t) for f,t in zip(fs,key)) for key,c in P.items())
def chisq_moment(df,h):return prod(df+2*j for j in range(h))
def signed_chi_moment(df,m):return chisq_moment(df,m//2) if m%2==0 else 0
def tilted_row(i,L,C,tilt):
    s=len(C)
    S=tuple(tuple(C[a][b]+sum(L[j][a]*L[j][b] for j in range(i+1,N))
                    for b in range(s)) for a in range(s))
    wick=wick_func(S)
    @lru_cache(None)
    def f(t):
        tt=tuple(j-N for j in t)
        # Expand (sqrt(chi^2) L_i + centered Gaussian)^multiindex;
        # random row signs allowed because H is invariant under row sign.
        return sum(signed_chi_moment(N-i+2*tilt,len(M))*
                   prod(L[i][tt[k]] for k in M)*
                   wick(tuple(tt[k] for k in range(len(tt)) if k not in M))
                   for p in range(0,len(tt)+1,2) for M in combinations(range(len(tt)),p))
    return f

DA=power(det([[var(i,j) for j in range(N)] for i in range(N)]),2)
def replay(L,C,H,q):
    V=cov_from_loading(L,C); w=wick_func(V)
    num=expected(mul(power(DA,q),H),[w]*N)
    den=expected(power(DA,q),[w]*N)
    expden=prod(chisq_moment(N-i,q) for i in range(N))
    assert den==expden
    bart=expected(H,[tilted_row(i,L,C,q) for i in range(N)])
    assert num==den*bart,(num,den,bart)
    return bart

def det_numeric(M):
    return sum(sgn(p)*prod(row[j] for row,j in zip(M,p)) for p in permutations(range(len(M))))
def gram_numeric(rows,k):
    return [[sum(row[a]*row[b] for row in rows) for b in range(k)] for a in range(k)]
def singleton_replay(rng):
    # Arbitrarily shifted Gram with one affine changing row.
    # A direct Gram determinant and its Cauchy-Binet decomposition agree.
    k=rng.randint(1,5); n=rng.randint(k,6)
    X=[[rng.randint(-3,3) for _ in range(k)] for _ in range(n)]
    extra=[[rng.randint(-2,2) for _ in range(k)] for _ in range(2)]
    delta=[rng.randint(-3,3) for _ in range(k)]
    ind=rng.randrange(n)
    def val(t):
        rows=[r[:] for r in X]+extra
        rows[ind]=[v+t*d for v,d in zip(rows[ind],delta)]
        return det_numeric(gram_numeric(rows,k))
    rows=X+extra
    c0=c1=c2=0
    for ix in combinations(range(len(rows)),k):
        U=[rows[i][:] for i in ix]; a=det_numeric(U); b=0
        if ind in ix:
            U[ix.index(ind)]=delta; b=det_numeric(U)
        c0+=a*a; c1+=2*a*b; c2+=b*b
    for t in [-3,-1,0,2,4]:
        assert val(t)==c0+c1*t+c2*t*t
        assert val(t)+val(-t)==2*(c0+c2*t*t)
    assert c2>=0
    return c2

def main():
    cases=[]
    # In both wide fixtures Z loading has a zero coordinate at singleton,
    # but the joint loading has full rank; residual SPD strictly.
    Ls=[
      ([[1,0,1,1],[0,1,-1,2],[1,2,3,0]],
       [[4,1,-1,1],[1,4,0,-1],[-1,0,4,1],[1,-1,1,4]],3,[[1,-1,2]]),
      ([[2,-1,1],[1,1,2],[1,3,0]],
       [[5,1,-2],[1,3,1],[-2,1,5]],2,[[2,1],[1,-1]]),
    ]
    for label,(L,C,k,extra) in enumerate(Ls):
        assert L[-1][-1]==0
        # Strict SPD via diagonal dominance or principal minor check.
        for j in range(1,len(C)+1):assert det_numeric([row[:j] for row in C[:j]])>0
        assert any(det_numeric([[row[j] for j in J] for row in L]) for J in combinations(range(len(C)),3))
        for h,q in [(0,0),(1,0),(1,1),(2,1),(2,2)]:
            H=mul(gram_det(tuple(range(N,N+k)),extra),power(norm2(N+k,2),h))
            cases.append(dict(kind='shifted-wide',fixture=label,h=h,tilt=q,value=replay(L,C,H,q)))
    # Three scalar columns, singleton affects only third; residual cross-correlation allowed.
    L=[[1,2,1],[3,1,-2],[0,0,2]]
    C=[[5,-1,2],[-1,4,-1],[2,-1,5]]
    for powers,q in [((1,1,1),0),((1,2,1),1),((2,1,2),1),((1,1,2),2)]:
        H=prodpoly([power(norm2(N+j,j),p) for j,p in enumerate(powers)])
        cases.append(dict(kind='essential-scalar',powers=powers,tilt=q,value=replay(L,C,H,q)))
    rng=random.Random(20261231)
    slopes=[singleton_replay(rng) for _ in range(60)]
    # Sharpness of the sign-convex lemma, not full determinant monotonicity.
    # p=1/4, fixed affine offset: (sqrt(1+t)+sqrt(1-t))/2 < 1 for 0<t<1.
    # For t=3/5, square of average = (1+sqrt(1-t²))/2=9/10.
    t=Fraction(3,5); averaged_square=(1+Fraction(4,5))/2
    assert averaged_square==Fraction(9,10)<1
    # Two affected unit factors: (t-1)^2(t+1)^2 strictly falls for 0<t<1.
    assert (t*t-1)**2==Fraction(256,625)<1
    out=dict(exact_raw_vs_bartlett=cases,shifted_minor_sign_replays=len(slopes),
        positive_slope_count=sum(x>0 for x in slopes),fractional_counterexample_squared=str(averaged_square),
        multi_affected_counterexample=str((t*t-1)**2))
    path=Path(__file__).with_suffix('.json')
    path.write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
