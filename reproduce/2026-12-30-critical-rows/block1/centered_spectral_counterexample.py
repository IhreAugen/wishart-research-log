"""Exact centered-Gaussian spectral derivative counterexample at 2 rows, 2-column first block, 3 scalar targets.
Uses circular phase averaging, proper-complex Gaussian Wick. Independent real moment interpolation below.
"""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sympy as S
import json,math,itertools

l=((0,-1),(1,0),(-1,-1))
c=(-1,1,1)
def add(x,y):return x[0]+y[0],x[1]+y[1]
def mul(x,y):return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def conj(x):return x[0],-x[1]
def coeff(C):
    p={(0,)*5:(1,0)}
    for i,(a,b) in enumerate(l):
        q=defaultdict(lambda:(0,0))
        for k,v in p.items():
            for j,w in [(0,(a,-b)),(1,(a,b)),(i+2,(1,0))]:
                z=list(k);z[j]+=1;z=tuple(z)
                q[z]=add(q[z],mul(v,w))
        p=dict(q)
    @lru_cache(None)
    def wick(a,b):
        if sum(a)!=sum(b):return F(0)
        if not sum(a):return F(1)
        i=next(i for i in range(3) if a[i]);a1=list(a);a1[i]-=1
        z=F(0)
        for j in range(3):
            if b[j]:
                b1=list(b);b1[j]-=1;z+=2*C[i][j]*b[j]*wick(tuple(a1),tuple(b1))
        return z
    out=defaultdict(lambda:F(0));imag=defaultdict(lambda:F(0))
    for a,v in p.items():
        for b,w in p.items():
            if a[:2]!=b[:2]:continue
            m=mul(v,conj(w))
            # For real C, conjugate term cancels imaginary part in summed inner product.
            out[a[:2]]+=m[0]*wick(a[2:],b[2:]);imag[a[:2]]+=m[1]*wick(a[2:],b[2:])
    assert not any(imag.values())
    return dict(out)

def evaluate(C):
    s,t,x,y=S.symbols('s t x y')
    u=(s+t)**2/4;v=(s-t)**2/4
    H=S.expand(sum(S.Rational(value.numerator,value.denominator)*(u**i*v**j+v**i*u**j)/2 for (i,j),value in coeff(C).items()))
    Hx=S.expand(H.subs({s:S.sqrt(x),t:S.sqrt(y)}))
    assert not Hx.has(S.sqrt(x),S.sqrt(y))
    return Hx,S.diff(Hx,x).subs({x:S.Rational(1,4),y:1}),S.diff(H,s).subs({s:S.Rational(1,2),t:1})

def main():
    ds=[F(0),F(1,100),F(1,10),F(1)]
    out=[]
    for d in ds:
        C=[[2*c[i]*c[j]+d*(i==j) for j in range(3)] for i in range(3)]
        H,dx,dsing=evaluate(C)
        if d==0:assert dx==-S.Rational(181,128)
        if d==F(1,100):assert dx<0
        out.append(dict(delta=str(d),cov=[[str(x) for x in r] for r in C],poly=str(H),eigenvalue_slope=str(dx),singular_slope=str(dsing)))
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
if __name__=='__main__':main()
