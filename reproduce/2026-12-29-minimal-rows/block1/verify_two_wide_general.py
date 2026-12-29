"""Exact arbitrary-width audit using dual-number mixed determinant expansion
and independent raw-row Wick enumeration."""
from fractions import Fraction as F
from functools import lru_cache
import itertools as it,math,json,random
from verify_one_wide import padd,pprod,ppow,perm_sign,exact_det_moment
from verify_two_wide_units import tilted as tilted2
def ff(a,j):return math.prod(a-i for i in range(j))
def coeff(n,d,k,j):return ff(n-j,k-j)*ff(n+d,j)
def dadd(u,v):return u[0]+v[0],u[1]+v[1]
def dmul(u,v):return u[0]*v[0],u[0]*v[1]+u[1]*v[0]
def det_dual(M):
    size=len(M);val=(F(0),F(0))
    for p in it.permutations(range(size)):
        mon=(F(perm_sign(p)),F(0))
        for i,j in enumerate(p):mon=dmul(mon,M[i][j])
        val=dadd(val,mon)
    return val
def cross(L): return [[sum(row[i]*row[j] for row in L) for j in range(len(L[0]))] for i in range(len(L[0]))]
def tilt_general(n,d,C,K):
    k=len(C)-1; B=[[a+b for a,b in zip(x,y)] for x,y in zip(C,K)]
    Cdual=[[(C[i][j],-2*C[i][k]*C[j][k]) for j in range(k)] for i in range(k)]
    Kdual=[[(K[i][j],-2*(B[i][k]*B[j][k]-C[i][k]*C[j][k])) for j in range(k)] for i in range(k)]
    # Multilinearity of determinant in columns yields mixed coefficients, with true
    # differentiation of both covariance matrices by dual-number arithmetic.
    md=(F(0),F(0))
    for mask in range(1<<k):
        j=mask.bit_count()
        A=[[Kdual[x][y] if mask>>y&1 else Cdual[x][y] for y in range(k)] for x in range(k)]
        v=det_dual(A); a=coeff(n,d,k,j)
        md=dadd(md,(a*v[0],a*v[1]))
    return (n*B[k][k]+d*K[k][k])*md[0]-md[1]
def raw_wick(n,r,k,C,L,alpha):
    K=cross(L);B=[[a+b for a,b in zip(x,y)] for x,y in zip(C,K)];width=r+k+1
    cov=[[int(i==j) for j in range(r)]+L[i] for i in range(r)]
    cov += [[L[i][j] for i in range(r)]+B[j] for j in range(k+1)]
    zero=(0,)*(n*width)
    def v(i,j):
        u=list(zero);u[i*width+j]=1;return {tuple(u):1}
    def gram(cols):
        ret={}
        for rows in it.combinations(range(n),len(cols)):
            D={}
            for perm in it.permutations(cols):
                mon={zero:perm_sign(perm)}
                for i,j in zip(rows,perm):mon=pprod(mon,v(i,j))
                D=padd(D,mon)
            ret=padd(ret,pprod(D,D))
        return ret
    @lru_cache(None)
    def wick(p):
        if not sum(p):return F(1)
        if sum(p)%2:return F(0)
        i=next(i for i,x in enumerate(p) if x)
        a=list(p);a[i]-=1;out=F(0)
        for j,m in enumerate(a):
            if m:
                a[j]-=1
                out+=m*cov[i][j]*wick(tuple(a))
                a[j]+=1
        return out
    def ex(p):
        return sum(x*math.prod(wick(u[i*width:(i+1)*width]) for i in range(n)) for u,x in p.items())
    a=ppow(gram(list(range(r))),alpha,zero)
    b=pprod(gram(list(range(r,r+k))),gram([r+k]))
    ea=ex(a); eb=ex(b); both=ex(pprod(a,b))/ea
    assert ea==exact_det_moment(n,r,alpha)
    assert eb==tilt_general(n,0,C,K)
    assert both==tilt_general(n,2*alpha,C,K)
    assert both>eb
    return {"N":n,"r":r,"k":k,"alpha":alpha,"base":str(eb),"tilted":str(both),"normalizer":str(ea)}
def cert(n,k,d,x,c,u,c0,k0,check_general):
    # K0=I, C0 diagonal, positive Schur remainders.
    C=[[x[i]*int(i==j) for j in range(k)]+[c[i]] for i in range(k)]
    C+=[list(c)+[c0+sum(ci*ci/xi for ci,xi in zip(c,x))]]
    K=[[F(i==j) for j in range(k)]+[u[i]] for i in range(k)]
    K+=[list(u)+[k0+sum(ui*ui for ui in u)]]
    a0=ff(n,k); aa=[coeff(n,d,k,j)-a0 for j in range(k+1)]
    M0=a0*math.prod(xi+1 for xi in x)
    dm=sum(aa[mask.bit_count()]*math.prod(x[i] for i in range(k) if not mask>>i&1) for mask in range(1<<k))
    rem=n*dm*c0+((n+d)*dm+d*M0)*k0
    delta=rem
    for i in range(k):
        v=[j for j in range(k) if j!=i]
        P=Q=F(0)
        for mask in range(1<<(k-1)):
            m=mask.bit_count(); mon=math.prod(x[j] for pos,j in enumerate(v) if not mask>>pos&1)
            P+=aa[m]*mon;Q+=aa[m+1]*mon
        R=a0*math.prod(x[j]+1 for j in v)
        assert x[i]*P+Q==dm
        assert 4*Q<=(n+2)*(n+d+2)*P+n*d*R
        h11=(n+2)*P+n*Q/x[i];h22=(n+d)*x[i]*P+(n+d+2)*Q+d*M0
        assert h11*h22>4*Q*Q
        delta+=h11*c[i]**2+4*Q*c[i]*u[i]+h22*u[i]**2
    assert delta>0
    if check_general: assert delta==tilt_general(n,d,C,K)-tilt_general(n,0,C,K)
def main():
    rng=random.Random(2912293); out=[]
    for n,r,k,a in [(3,3,3,1),(3,2,3,1),(4,2,4,1),(4,3,2,1),(2,2,2,1),(3,1,3,1)]:
        seed=[[rng.randrange(-2,3) for _ in range(k+1)] for _ in range(k+1)]
        C=[[F(sum(seed[i][t]*seed[j][t] for t in range(k+1))+int(i==j)) for j in range(k+1)] for i in range(k+1)]
        L=[[rng.randrange(-2,3) for _ in range(k+1)] for _ in range(r)]
        d=raw_wick(n,r,k,C,L,a);out.append(d);print(d,flush=True)
        if k==2:assert tilt_general(n,F(3,7),C,cross(L))==tilted2(n,F(3,7),C,cross(L))
    for j in range(320):
        k=1+j%8;n=rng.randrange(max(k,2),max(k,2)+7);d=F(rng.randrange(1,100),rng.randrange(1,15))
        x=[F(rng.randrange(1,16),rng.randrange(1,12)) for _ in range(k)]
        c=[F(rng.randrange(-8,9),rng.randrange(1,6)) for _ in range(k)]
        u=[F(rng.randrange(-8,9),rng.randrange(1,6)) for _ in range(k)]
        c0=F(rng.randrange(1,15),rng.randrange(1,6));k0=F(rng.randrange(0,5),rng.randrange(1,6))
        cert(n,k,d,x,c,u,c0,k0,k<=4)
    print("320 certificate fixtures, k=1..8, 160 independent dual-number checks",flush=True)
    with open("verify_two_wide_general.json","w") as f:json.dump({"raw":out,"certificate_fixtures":320,"independent_dual_checks":160},f,indent=2)
if __name__=="__main__":main()
