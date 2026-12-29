"""Independent exact upper-tail comparison in saturated 2×2 + 2×2 + scalar.
Raw complex phase/Wick evaluation versus shape-polynomial interpolation.
Also checks shared determinant mixed identity using ordinary moments. No sampling."""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
import itertools as it, math, json, random
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'block2'))
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'block1'))
from verify_one_wide import cmul,cadd,conj,pprod,padd
from verify_scalar_powers import series_moment, interpolate,add,outer,scale
Z=(0,0);ONE=(F(1),F(0));zero=(0,)*5

def prod(p,q):
    out=defaultdict(lambda:Z)
    for a,x in p.items():
        for b,y in q.items():
            k=tuple(i+j for i,j in zip(a,b));out[k]=cadd(out[k],cmul(x,y))
    return {k:v for k,v in out.items() if v!=Z}
def scalar_mono(var,co):
    z=list(zero);z[var]=1;return tuple(z),co
def lin(L,i):
    a,b=L[0][i],L[1][i]
    return dict([scalar_mono(0,(a,-b)),scalar_mono(1,(a,b)),scalar_mono(i+2,ONE)])
def multi(terms):
    p={zero:ONE}
    for x in terms:p=prod(p,x)
    return p

def pgap(i,j):
    # U,V = T+G,T or T,T+G, with T~Exp(rate2), independent G~Exp(1).
    m=i+j;c=[F(0)]*(m+1)
    for k in range(i+1):c[k]+=F(math.comb(i,k)*math.factorial(m-k),2**(m-k+1))
    for k in range(j+1):c[k]+=F(math.comb(j,k)*math.factorial(m-k),2**(m-k+1))
    return c

def raw_gap(L,C,h):
    z=[lin(L,i) for i in range(3)]
    zz=[multi([z[0],z[1]]+[z[2]]*h),multi([z[1]]*2+[z[2]]*h),multi([z[0]]*2+[z[2]]*h)]
    @lru_cache(None)
    def wick(a,b):
        if sum(a)!=sum(b):return F(0)
        if sum(a)==0:return F(1)
        i=next(i for i in range(3) if a[i]);a1=list(a);a1[i]-=1
        out=F(0)
        for j in range(3):
            if b[j]:
                b1=list(b);b1[j]-=1;out+=2*C[i][j]*b[j]*wick(tuple(a1),tuple(b1))
        return out
    def group(p):
        a=defaultdict(list)
        for k,v in p.items():a[k[:2]].append((k[2:],v))
        return a
    def inner(p,q):
        p,q=group(p),group(q);out=defaultdict(lambda:Z)
        for k in p.keys()&q.keys():
            v=Z
            for a,c in p[k]:
                for b,d in q[k]:
                    z=cmul(c,conj(d));w=wick(a,b);v=cadd(v,(z[0]*w,z[1]*w))
            for i,b in enumerate(pgap(*k)):out[i]=cadd(out[i],(b*v[0],b*v[1]))
        return out
    a,b=inner(zz[0],zz[0]),inner(zz[1],zz[2]);assert all(w[1]==0 for w in a.values())
    return [(a[i][0]-b[i][0])/2 for i in range(h+3)]

def evalpoly(c,g):return sum(v*g**j for j,v in enumerate(c))
def gamma_eval(c,d):return sum(v*math.prod(1+d+i for i in range(j)) for j,v in enumerate(c))
def shifted_gap(c,t):return sum(v*sum(F(math.comb(j,l))*t**(j-l)*math.factorial(l) for l in range(j+1)) for j,v in enumerate(c))
def fixture(R,T,S,eta,w,v):
    xi=[R*a+T*b for a,b in zip(eta,w)];C0=add(S,outer(xi,xi));C=[list(C0[i])+[R*xi[i]] for i in range(2)]+[[R*x for x in xi]+[R*R]]
    L=[[T*a-R*b for a,b in zip(eta,w)]+[T],list(v)+[F(0)]];K=[[sum(row[i]*row[j] for row in L) for j in range(3)] for i in range(3)]
    return L,C,K

def main():
    rng=random.Random(29122903);fixtures=[]
    for R,T in [(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(12,13),F(5,13))]:
        for S,eta,w,v in [([[F(1,100),0],[0,F(1,100)]],[F(10),F(1)],[-F(10),F(2)],[F(1),F(-1)]),([[F(1,7),0],[0,F(3,2)]],[F(1),F(0)],[F(0),F(3)],[F(0),F(0)]),([[F(3),F(1)],[F(1),F(2)]],[F(2),F(-1)],[F(3),F(4)],[F(-2),F(1)])]:fixtures.append(fixture(R,T,S,eta,w,v))
    moments=0;thresholds=0;min_ratio=None;negative_derivative=[];out=[]
    for idx,(L,C,K) in enumerate(fixtures):
        for h in [0,1,2,3,5]:
            pol=raw_gap(L,C,h);base=gamma_eval(pol,F(0));assert base>0
            for d in [F(0),F(1,7),F(1,2),F(2),F(7,3)]:
                a=gamma_eval(pol,d);b=series_moment(2,2,d/2,h,C,K);assert a==b,(idx,h,d,a,b);moments+=1
            for t in [F(1,100),F(1,5),F(1),F(3),F(10)]:
                val=shifted_gap(pol,t)-base;assert val>=0,(idx,h,t,val);thresholds+=1
                ratio=val/base
                if min_ratio is None or ratio<min_ratio[0]:min_ratio=(ratio,idx,h,t)
            if pol[1]<0:negative_derivative.append((idx,h,str(pol[1]),[str(z) for z in pol]))
            out.append(dict(fixture=idx,h=h,poly=[str(v) for v in pol],base=str(base),threshold1=str(shifted_gap(pol,F(1))-base)))
    # Exact illustration of conditional-value versus threshold order under one carefully
    # constructed SPD covariance if a negative derivative arises; not required by theorem.
    with open('verify_increasing_first.json','w') as file:json.dump(dict(fixtures=len(fixtures),moment_identity_checks=moments,threshold_checks=thresholds,minimum_relative_tail_improvement=list(map(str,min_ratio)),negative_derivatives=negative_derivative,values=out),file,indent=2)
    print('checks:',moments,'exact shape vs phase moment identities;',thresholds,'exact upper-tail differences; negative slope cases:',len(negative_derivative),'minimum relative gain:',tuple(map(str,min_ratio)))
if __name__=='__main__':main()
