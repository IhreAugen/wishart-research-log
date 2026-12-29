"""Exact raw-row Wick audit for mixed-width determinant tilt with two unit targets."""
from functools import lru_cache
from fractions import Fraction as F
import itertools as it
import math,json
from verify_one_wide import padd,pprod,ppow,perm_sign,exact_det_moment
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mat_add(a,b):return [[x+y for x,y in zip(i,j)] for i,j in zip(a,b)]
def cross(L):return [[sum(row[i]*row[j] for row in L) for j in range(len(L[0]))] for i in range(len(L[0]))]
def adj(a):return [[a[1][1],-a[0][1]],[-a[1][0],a[0][0]]]
def det2(a):return a[0][0]*a[1][1]-a[0][1]*a[1][0]
def submat(A):return [row[:2] for row in A[:2]]
def quad(a,M,b):return sum(a[i]*M[i][j]*b[j] for i in range(2) for j in range(2))
def scale(x,a):return [[x*v for v in row] for row in a]
def tilted(n,d,C,K):
    B=mat_add(C,K); C2=submat(C); B2=submat(B);K2=submat(K)
    b=[B[i][2] for i in range(2)];c=[C[i][2] for i in range(2)]
    mu=mat_add(scale(n,B2),scale(d,K2)); A=adj(mu)
    md=det2(mu)-n*det2(B2)-d*(det2(B2)-det2(C2))
    r=n*B[2][2]+d*K[2][2]
    cov=2*((n+d)*quad(b,A,b)-d*quad(c,A,c)-(n+d)*quad(b,adj(B2),b)+d*quad(c,adj(C2),c))
    return md*r+cov

def raw(n,r,C,L,alpha):
    K=cross(L); B=mat_add(C,K); width=r+3
    S=[[int(i==j) for j in range(r)]+list(L[i]) for i in range(r)]
    S += [[L[i][j] for i in range(r)]+B[j] for j in range(3)]
    zero=(0,)*(n*width)
    def var(i,j):
        v=list(zero);v[i*width+j]=1
        return {tuple(v):1}
    def gram(cols):
        D={}
        for rows in it.combinations(range(n),len(cols)):
            minor={}
            for perm in it.permutations(cols):
                # permutation sign computed relative to sorted cols
                mon={zero:perm_sign(perm)}
                for i,j in zip(rows,perm):mon=pprod(mon,var(i,j))
                minor=padd(minor,mon)
            D=padd(D,pprod(minor,minor))
        return D
    @lru_cache(None)
    def wick(k):
        if not sum(k): return F(1)
        if sum(k)%2:return F(0)
        i=next(i for i,v in enumerate(k) if v>0)
        l=list(k); l[i]-=1
        out=F(0)
        for j,m in enumerate(l):
            if m:
                l[j]-=1
                out+=m*S[i][j]*wick(tuple(l))
                l[j]+=1
        return out
    def expect(p):
        return sum(v*math.prod(wick(k[i*width:(i+1)*width]) for i in range(n)) for k,v in p.items())
    DA=ppow(gram(list(range(r))),alpha,zero)
    targ=pprod(gram([r,r+1]),gram([r+2]))
    denom=expect(DA); base=expect(targ); til=expect(pprod(DA,targ))/denom
    assert denom==exact_det_moment(n,r,alpha)
    assert base==tilted(n,0,C,K)
    assert til==tilted(n,2*alpha,C,K)
    assert til>base
    return {"N":n,"r":r,"alpha":alpha,"base":str(base),"tilted":str(til),"denominator":str(denom)}

def cert(n,d,a,b,s,t,u,v,c_rem,k_rem):
    C=[[a,F(0),s],[0,b,t],[s,t,s*s/a+t*t/b+c_rem]]
    K=[[F(1),F(0),u],[0,F(1),v],[u,v,u*u+v*v+k_rem]]
    J1=(n-1)*b+2*n-1+d; J2=(n-1)*a+2*n-1+d
    M0=n*(n-1)*(a+1)*(b+1); lam=(n-1)*(a+b)+2*n-1+d
    q0=n*lam*C[2][2]+(M0+(n+d)*lam)*K[2][2]
    q0+=2*((n-1)*(s*s+t*t)+2*J1*s*u+2*J2*t*v+J1*u*u+J2*v*v)
    diff=(tilted(n,d,C,K)-tilted(n,0,C,K))/d
    assert diff==q0
    zs=n*lam*c_rem+(M0+(n+d)*lam)*k_rem
    for ai,ji,si,ui in ((a,J1,s,u),(b,J2,t,v)):
        q11=n*lam/ai+2*(n-1);q22=M0+(n+d)*lam+2*ji; q12=2*ji
        assert q11*q22-q12*q12>0
        zs+=q11*si*si+2*q12*si*ui+q22*ui*ui
    assert zs==diff and diff>0
def main():
    C=[[F(5),F(1),F(-2)],[F(1),F(4),F(1)],[F(-2),F(1),F(3)]]
    cases=[
        (2,2,C,[[1,-2,1],[2,1,-1]],1),
        (2,2,C,[[1,-2,1],[2,1,-1]],2),
        (3,2,C,[[1,1,-1],[0,0,2]],1),
        (3,3,C,[[1,2,1],[0,-1,-2],[1,0,1]],1),
        (2,2,C,[[0,0,1],[0,0,2]],1),
        (2,2,C,[[1,2,0],[0,0,2]],1),
        (2,1,C,[[1,2,-1]],1),
    ]
    rawdata=[]
    for case in cases:
        dat=raw(*case);print("raw Wick",dat,flush=True);rawdata.append(dat)
    import random
    rng=random.Random(291229)
    for _ in range(256):
        n=rng.randrange(2,12); d=F(rng.randrange(1,31),rng.randrange(1,12))
        a,b,c_rem=[F(rng.randrange(1,30),rng.randrange(1,10)) for _ in range(3)]
        s,t,u,v=[F(rng.randrange(-15,16),rng.randrange(1,8)) for _ in range(4)]
        k_rem=F(rng.randrange(0,10),rng.randrange(1,10))
        cert(n,d,a,b,s,t,u,v,c_rem,k_rem)
    print("256 exact congruence / PSD certificate checks",flush=True)
    # Strong cancellation with negative d^2 coefficient (yet full cubic positive).
    C=[[F(401,10),0,20],[0,F(1,10),0],[20,0,F(101,10)]]
    L=[[1,0,-1],[0,1,0]]
    K=cross(L)
    f=lambda d:tilted(2,F(d),C,K)
    f0,f1,f2,f3=(f(i) for i in range(4))
    b3=(f3-3*f2+3*f1-f0)/6
    b2=(f2-2*f1+f0-6*b3)/2
    b1=f1-f0-b2-b3
    assert b2<0 and b1>0 and b3>0 and b2*b2<4*b1*b3
    print("negative polynomial coefficient fixture",str(f0),str(b1),str(b2),str(b3),flush=True)
    with open("verify_two_wide_units.json","w") as file:
        json.dump({"raw_Wick":rawdata,"certificate_checks":256,"negative_coefficient":[str(x) for x in [f0,b1,b2,b3]]},file,indent=2)
if __name__=="__main__":main()
