"""Exploratory exact integer-power determinant-VALUE coefficients at 2 real rows.

Uses complex circular variables of a standard real 2x2 conditioning matrix
and independent proper complex Gaussian residuals. The finite scan is not a
proof of positivity even when all sampled polynomials have positive coeffs.
"""
from fractions import Fraction as F
from math import comb,factorial,prod
from functools import lru_cache
from collections import defaultdict
from pathlib import Path
import random,json,time

# Gaussian integer arithmetic. Integral covariance/loadings; /2 only at end.
def cmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def cadd(a,b):return(a[0]+b[0],a[1]+b[1])
def conj(a):return (a[0],-a[1])
def addword(word,i):return word[:i]+(word[i]+1,)+word[i+1:]
zero=(0,)*5
def mul_linear(P,coeff):
    Q=defaultdict(lambda:(0,0))
    for key,c in P.items():
        for i,a in enumerate(coeff):
            if a!=(0,0):
                k=addword(key,i);Q[k]=cadd(Q[k],cmul(c,a))
    return {k:v for k,v in Q.items() if v!=(0,0)}
@lru_cache(None)
def amom(i,j):
    out=[F(0)]*(max(i,j)+1)
    for a,b in ((i,j),(j,i)):
        for k in range(a+1):
            out[k]+=F(comb(a,k)*factorial(a-k+b),2**(a-k+b+1))
    return out
def wick(C):
    C=tuple(tuple(row) for row in C)
    @lru_cache(None)
    def f(a,b):
        if sum(a)!=sum(b):return 0
        if sum(a)==0:return 1
        i=next(j for j,v in enumerate(a) if v)
        aa=addword(a,i)
        # subtract 2 after helper increments 1
        aa=aa[:i]+(aa[i]-2,)+aa[i+1:]
        ret=0
        for j,v in enumerate(b):
            if v and C[i][j]:
                bb=b[:j]+(b[j]-1,)+b[j+1:]
                ret+=b[j]*2*C[i][j]*f(aa,bb)
        return ret
    return f
def coefficient(L,C,p,h,exact=True):
    linear=[]
    for j in range(3):
        a,b=L[0][j],L[1][j]
        linear.append([(a,-b),(a,b)]+[(int(i==j),0) for i in range(3)])
    z={zero:(1,0)}
    for _ in range(h):z=mul_linear(z,linear[2])
    groups=[]
    for j in range(2*p+1):
        H=z
        for _ in range(j):H=mul_linear(H,linear[0])
        for _ in range(2*p-j):H=mul_linear(H,linear[1])
        g=defaultdict(list)
        for key,c in H.items():g[key[:2]].append((key[2:],c))
        groups.append(g)
    W=wick(C)
    angular=defaultdict(int)
    for j in range(2*p+1):
        # (bar B1 B2)^(2p-j) (B1 bar B2)^j
        sign=(-1)**(p+j)*comb(2*p,j)
        for key,holo in groups[j].items():
            anti=groups[2*p-j].get(key,[])
            v=0
            for a,c in holo:
                for b,d in anti:
                    v+=cmul(c,conj(d))[0]*W(a,b)
            angular[key]+=sign*v
    out=[F(0)]*(2*p+h+1)
    for (i,j),c in angular.items():
        for k,w in enumerate(amom(i,j)):
            out[k]+=(F(c,2**(2*p))*w if exact else c*float(w)/2**(2*p))
    return out

def sample_C(r):
    G=[[r.randint(-3,3) for _ in range(3)] for j in range(3)]
    return [[sum(a[i]*a[j] for a in G)+int(i==j) for j in range(3)] for i in range(3)]
def derivative(P,g):return sum(k*v*g**(k-1) for k,v in enumerate(P) if k)
def main():
    r=random.Random(20261231)
    controls=[]
    # Independent centered B,Z: output constant independent of A det.
    for p,h in [(1,1),(2,1),(2,2),(3,1)]:
        C=[[1,0,0],[0,1,0],[0,0,1]];L=[[0]*3 for _ in range(2)]
        P=coefficient(L,C,p,h)
        expected=prod(1+2*i for i in range(p))*prod(2+2*i for i in range(p))*prod(2+2*i for i in range(h))
        assert P[0]==expected and all(v==0 for v in P[1:])
        controls.append([p,h,str(P[0])])
    # Zero residual B=A, Z=A e1: exact D_A^p times E ||A e1||^(2h)|g.
    for p,h in [(1,1),(2,2),(3,1),(2,3)]:
        P=coefficient([[1,0,1],[0,1,0]],[[0]*3 for _ in range(3)],p,h)
        assert all(v==0 for v in P[:2*p])
        # Under |det| conditioning, first-column squared norm s GIG(-)
        # recurrence mu_{j+1}=(2j+1)mu_j+g^2 mu_{j-1}, mu0=1, mu1=1+g.
        if h==1:expected=[1,1]
        elif h==2:expected=[3,3,1]
        elif h==3:expected=[15,15,6,1]
        assert P[2*p:]==expected,(P,expected)
    findings=[]; count=0; negcoeff=0; negderiv=0; started=time.time()
    groups=[(2,1,120),(2,2,120),(2,3,70),(3,1,70),(3,2,50)]
    for p,h,n in groups:
        groupbad=0
        for i in range(n):
            L=[[r.randint(-5,5) for j in range(3)] for k in range(2)]
            C=sample_C(r)
            P=coefficient(L,C,p,h);count+=1
            if any(v<0 for v in P[1:]):
                negcoeff+=1;groupbad+=1
                grid=[F(1,100),F(1,10),F(1,2),F(1),F(2),F(5),F(20),F(100)]
                bad=[(str(g),str(derivative(P,g))) for g in grid if derivative(P,g)<0]
                negderiv+=len(bad)
                if len(findings)<25 or bad:findings.append(dict(p=p,h=h,L=L,C=C,coeffs=list(map(str,P)),negative_grid=bad))
        print('p,h,count,bad,time',p,h,n,groupbad,round(time.time()-started,2),flush=True)
    out=dict(controls=controls,fixtures=count,negative_coefficients=negcoeff,negative_derivative_grid=negderiv,specific=findings)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out.keys(),count,negcoeff,negderiv)
if __name__=='__main__':main()
