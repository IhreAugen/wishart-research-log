from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb
D=10000
def moments(A,B,C):
    @lru_cache(None)
    def m(i,j):
        if min(i,j)<0:return (0,0)
        if i==j==0:return (1,0)
        def t(n,a,x):
            v,d=x
            return n*a[0]*v,n*(a[0]*d+a[1]*v)
        if i==0:return t(j-1,B,m(0,j-2))
        x=t(i-1,A,m(i-2,j)); y=t(j,C,m(i-1,j-1))
        return x[0]+y[0],x[1]+y[1]
    return m
def cov(p,q,a,b):
    f=moments((D+a*a,a*a),(D+b*b,b*b),(9900-a*b,-a*b))
    g=moments((D,0),(D,0),(9900,0))
    out=0
    for i,j in product(range(2*p+1),range(2*q+1)):
        x,dx=f(2*p-i,2*q-j);y,dy=f(i,j)
        out+=(-1)**(i+j)*comb(2*p,i)*comb(2*q,j)*(dx*y+x*dy)*g(i,j)[0]*g(2*p-i,2*q-j)[0]
    return F(2*out,D**(2*p+2*q))
assert cov(1,5,5,1)==F(-24828875240881001361857793,97656250000000000000)
assert cov(1,5,1,1)==F(132632538088683446172773883,610351562500000000000)
assert cov(2,3,3,2)==F(-34802042934839797335537,15258789062500000000)
# Independent exact 3-node Gaussian quadrature on six entries:
# nodes 0, ±sqrt(3), weights 2/3, 1/6, 1/6. Each entry degree <=4.
tot=F(0)
for a,b,c,d,e,f in product((-1,0,1),repeat=6):
    det=3*(b*f-c*e)-4*(a*f-c*d)
    zeros=(a,b,c,d,e,f).count(0)
    tot+=F(det**4*3**4*4**zeros,6**6)
assert tot==24*(3**2+4**2)**2
print("Three exact Wick comparisons and independent Gram elimination check passed.")
