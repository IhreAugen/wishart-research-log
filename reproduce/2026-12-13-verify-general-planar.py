#!/usr/bin/env python3
"""Exact Bernstein certificate for the negative planar determinant branch."""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb,lcm
import sympy as sp

def full(T0,T1,T2,P0,P1,P2,S):
    j,b,k=map(sp.Rational,('8/3','52/5','8/15'))
    return (2+j*(T0+T1)+b*(P0+P1)+2*k*T0*T1+j*(T0*P1+T1*P0)+2*P0*P1,
            1+2*S+j*(T2+T1+S*T0)+b*(P2+P1+S*P0)
            +k*(T1*T1+2*T0*T2)+j*(T0*P2+T1*P1+T2*P0)+P1*P1+2*P0*P2,
            2*S+j*(T2+S*T1)+b*(P2+S*P1)+2*k*T1*T2+j*(T1*P2+T2*P1)+2*P1*P2)


@lru_cache(None)
def layouts(deg,axis):
    n=deg[axis]
    stride=1
    for q in deg[axis+1:]: stride*=q+1
    block=stride*(n+1)
    size=1
    for q in deg: size*=q+1
    return n,[[i+j+k*stride for k in range(n+1)] for i in range(0,size,block) for j in range(stride)]

def halves(v,deg,axis):
    n,layout=layouts(deg,axis)
    left=[0]*len(v);right=left.copy()
    for ids in layout:
        vals=[v[k] for k in ids]
        left[ids[0]]=vals[0]<<n
        right[ids[n]]=vals[n]<<n
        for r in range(1,n+1):
            vals=[a+b for a,b in zip(vals,vals[1:])]
            left[ids[r]]=vals[0]<<(n-r)
            right[ids[n-r]]=vals[-1]<<(n-r)
    return left,right

def bern(poly):
    deg=poly.degree_list(); terms=poly.terms()
    vals=[]
    for ks in product(*(range(x+1) for x in deg)):
        v=Fraction(0)
        for os,c in terms:
            if all(o<=q for o,q in zip(os,ks)):
                v+=Fraction(int(c.p),int(c.q))*_ratio(deg,ks,os)
        vals.append(v)
    scale=lcm(*(v.denominator for v in vals))
    return deg,[int(v*scale) for v in vals]
def _ratio(deg,ks,os):
    r=Fraction(1)
    for d,k,o in zip(deg,ks,os): r*=Fraction(comb(k,o),comb(d,o))
    return r

def check(poly):
    deg,vals=bern(poly)
    stack=[(vals,0,())]
    visited=leaves=height=0
    cert=[]
    while stack:
        v,depth,path=stack.pop();visited+=1;height=max(height,depth)
        if min(v)>=0:
            leaves+=1;cert.append(path);continue
        if depth>=64 or visited>=200000:
            raise AssertionError((depth,visited,min(v),max(v)))
        a,b=halves(v,deg,depth%4)
        stack.extend([(b,depth+1,path+(1,)),(a,depth+1,path+(0,))])
    return deg,visited,leaves,height,cert

def main():
    t,B,U,V=sp.symbols("t B U V")
    m=(1-B)*(2*U-1);n=(1+B)*(2*V-1)
    x=(m-n)/2;e=(m+n)/2
    for a in [0,1]:
        s=(t+a)/4
        q=full(m*m+2*B,2*s*(x*(1+e)+B)+e*e,s*s*(1+e*e),
             B*B,-2*s*e*B,s*s*e*e,s*s)
        for i,f in enumerate(q,1):
            poly=sp.Poly(f-((1-B)/1000 if i==2 else 0),t,B,U,V)
            print(i,a,check(poly),flush=True)

if __name__=='__main__': main()
