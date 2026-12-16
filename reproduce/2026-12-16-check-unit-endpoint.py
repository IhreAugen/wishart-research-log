"""Exact independent checks of the (3,2,1), a=3 both-unit theorem."""
from functools import cache
from itertools import combinations, permutations, product
from fractions import Fraction as Q

a = 3
def det_terms(k, start):
    for rows in combinations(range(a), k):
        for p in permutations(range(k)):
            sign = (-1)**sum(p[i]>p[j] for i in range(k) for j in range(i+1,k))
            yield sign, list(zip(rows, (start+i for i in p)))

def eval_wick(S, means):
    @cache
    def row(inds,m):
        if not inds: return 1
        j,*tail=inds
        return m[j]*row(tuple(tail),m)+sum(S[j][k]*row(tuple(tail[:i]+tail[i+1:]),m) for i,k in enumerate(tail))
    terms = list(det_terms(3,0)); side = list(det_terms(2,3))
    ans=0
    for objects in product(terms,terms,side,side):
        sign=1; inds=[[] for _ in range(a)]
        for s,entries in objects:
            sign*=s
            for i,j in entries: inds[i].append(j)
        for iset,m in zip(inds,means):
            sign*=row(tuple(sorted(iset)),tuple(m))
            if not sign: break
        ans+=sign
    return ans

fixtures=[((0,0),(1,0,0,0,0)),((3,-2),(1,2,-1,1,2)),
          ((7,-7),(1,-1,1,2,-1)),((7,7),(1,2,0,-2,1)),
          ((-4,4),(0,1,1,2,0)),((2,3),(0,0,0,0,0)),
          ((1,-5),(2,1,0,-2,2))]
zero=(0,)*5
for (x,y), c in fixtures:
    S=[[8*int(i==j) for j in range(5)] for i in range(5)]
    S[0][3]=S[3][0]=x; S[1][4]=S[4][1]=y
    def shift(t): return eval_wick(S,[tuple(t*v for v in c),zero,zero])
    b0=shift(0); b2=Q(shift(2)-4*shift(1)+3*b0,12); b1=shift(1)-b0-b2
    for t in (-2,3): assert shift(t)==b0+b1*t*t+b2*t**4
    for t in (1,2,3):
        T=[[S[i][j]+t*c[i]*c[j] for j in range(5)] for i in range(5)]
        assert eval_wick(T,[zero]*a)==b0+a*b1*t+a*(a+2)*b2*t*t
    # Canonical gradient formula for det(A)^1 det(B)^1 (both variances 8).
    r=[Q(1),Q(5,3),Q(10,3)]
    t1,t2=Q(x*x,64),Q(y*y,64)
    H=lambda u,v: r[0]*(1-u)*(1-v)+r[1]*(u+v-2*u*v)+r[2]*u*v
    K=36*8**5
    assert b0==K*H(t1,t2)
    direct=H(t1,t2)*c[2]**2
    for j,z,other in ((0,x,t2),(1,y,t1)):
        p0=H(0,other); p1=H(1,other)-p0
        direct+=p0*c[j]**2+2*Q(z,8)*p1*c[j]*c[3+j]+p0*c[3+j]**2
    assert a*b1==Q(K,8)*direct
    assert b2>=0 and (b1>0 if any(c) else b1==b2==0)
    print((x,y),c,b1,b2)
print("PASS: seven rational fixtures, shift/scale/gradient identities.")
