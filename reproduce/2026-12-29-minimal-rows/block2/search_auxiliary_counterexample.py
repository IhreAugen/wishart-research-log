"""Exact rational search/validation for saturated N=3,4 scalar-target obstruction
via paired mean offsets. An analytic all-N limiting theorem is separate."""
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import math,json
def add(A,B):
    C=A.copy()
    for z,v in B.items():C[z]=C.get(z,0)+v
    return {z:v for z,v in C.items() if v}
def mul(A,B):
    C=defaultdict(int)
    for x,a in A.items():
        for y,b in B.items():C[tuple(i+j for i,j in zip(x,y))]+=a*b
    return {z:v for z,v in C.items() if v}
def power(A,b,z):
    out={z:1}
    for _ in range(b):out=mul(out,A)
    return out
@lru_cache(None)
def chi_mom(df,l):return math.prod(df+2*j for j in range(l))
def evaluate(P,N):
    # coordinate 0 is X~chi2_2, all others W_i~chi2_1
    M0=Mx=Mw=Mtw=0
    for ex,c in P.items():
        base=c*math.prod(chi_mom(2 if i==0 else 1,n) for i,n in enumerate(ex))
        x=2+2*ex[0];w=sum(1+2*j for j in ex[1:])
        M0+=base;Mx+=base*x;Mw+=base*w;Mtw+=base*(x*w+w*(w+2))
    assert M0>0 and Mx>0 and Mw>0 and Mtw>0
    return F(Mx,M0),F(Mw,M0),F(Mtw,M0),M0
def make_pair(N,L2):
    z=(0,)*(N-1)
    T={z:L2}
    for i in range(N-1):
        a=list(z);a[i]=1;T[tuple(a)]=1
    P=mul(T,T)
    out=[]
    for i in range(1,N-1):
        a=list(z);a[i]=1
        out.append(add(P,{tuple(a):-4*L2}))
    return out,z
def evaluate_full(P,N,L,s0,s1):
    # use moments E T, E X, E TW; coefficient of s is L*(L²+L*(2.5E T-4E X)+1.5 E TW)
    X,W,TW,M0=evaluate(P,N);T=X+W
    a=L*(L*L+L*(F(5,2)*T-4*X)+F(3,2)*TW)
    b=L**3/2+F(9,16)*L**2*T
    c=L**3/16
    return a,b,c,(s1-s0)*a+(s1*s1-s0*s0)*b+(s1**3-s0**3)*c
def main():
    hits=[]
    for N,maxb in [(3,24),(4,8)]:
        found=False
        for b in range(1,maxb+1):
            for L2 in range(1,4*b*(N-2)+5):
                ps,z=make_pair(N,L2);P={z:1}
                for a in ps:P=mul(P,power(a,b,z))
                X,W,TW,M0=evaluate(P,N);d=F(3,2)*X-F(5,2)*W
                disc=d*d-6*TW
                if d>0 and disc>0:
                    L=d/2
                    A,B,C,delta=evaluate_full(P,N,L,F(1,1000),F(1,100))
                    # check actual interval; shrink if required
                    s0,s1=F(1,1000),F(1,100)
                    while delta>=0:
                        s0/=2;s1/=2
                        A,B,C,delta=evaluate_full(P,N,L,s0,s1)
                        assert s1>F(1,10**12)
                    hit=dict(N=N,b=b,L2=L2,ell=str(L),moments=[str(X),str(W),str(TW)],
                             coefficients=[str(A),str(B),str(C)],s0=str(s0),s1=str(s1),difference=str(delta))
                    print("first exact singular-residual hit",hit,flush=True)
                    hits.append(hit);found=True;break
            if found:break
        if not found:print("no small-integer fixture",N,maxb,flush=True)
    with open("search_auxiliary_counterexample.json","w") as f:json.dump(hits,f,indent=2)
if __name__=="__main__":main()
