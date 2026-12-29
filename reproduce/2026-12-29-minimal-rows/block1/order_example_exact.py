"""Exact order-dependence with two width-two blocks plus one scalar,
all powers 1; all comparisons use the SAME SPD covariance."""
from fractions import Fraction as F
from functools import lru_cache
import itertools as it, math,json
from verify_one_wide import padd,pprod
from verify_two_wide_general import tilt_general
# Independent centered 4D residual has two canonical correlations s=99/100.
# The scalar Z loads with opposite signs into the first column of each block.
s=F(99,100);lam=F(1,100)
C=[[F(1),0,s,0],[0,F(1),0,s],[s,0,F(1),0],[0,s,0,F(1)]]
a=[lam,0,-lam,0]
S=[[C[i][j]+a[i]*a[j] for j in range(4)]+[a[i]] for i in range(4)]+[a+[F(1)]]
n=2;width=5;zero=(0,)*(n*width)
def v(i,j):
    k=list(zero);k[i*width+j]=1;return {tuple(k):1}
def gram2(i,j):return pprod(d:=padd(pprod(v(0,i),v(1,j)),{k:-x for k,x in pprod(v(0,j),v(1,i)).items()}),d)
@lru_cache(None)
def wick(m):
    if not sum(m):return F(1)
    if sum(m)%2:return F(0)
    i=next(i for i,x in enumerate(m) if x);l=list(m);l[i]-=1;res=F(0)
    for j,c in enumerate(l):
        if c:
            l[j]-=1;res+=c*S[i][j]*wick(tuple(l));l[j]+=1
    return res
def ex(poly):return sum(c*math.prod(wick(k[i*width:(i+1)*width]) for i in range(n)) for k,c in poly.items())
A=gram2(0,1);B=gram2(2,3);R=padd(pprod(v(0,4),v(0,4)),pprod(v(1,4),v(1,4)))
eAB=ex(pprod(A,B));eBR=ex(pprod(B,R));eAR=ex(pprod(A,R));eABR=ex(pprod(pprod(A,B),R))
res={"scalar_first":eABR-ex(R)*eAB,"wide_A_first":eABR-ex(A)*eBR,"wide_B_first":eABR-ex(B)*eAR,"tail_B_scalar":eBR-ex(B)*ex(R)}
assert res["scalar_first"]<0 and res["wide_A_first"]>0 and res["tail_B_scalar"]>0 and res["wide_A_first"]==res["wide_B_first"]
# Independent tilted MGF identity for wide A first, using Schur complement residual covariance.
# First diagonal covariance is diag(1+lam²,1), so K for other 3 coords is sum of scaled outer products.
K=[[sum(S[i][j]*S[i][l]/S[i][i] for i in range(2)) for l in range(2,5)] for j in range(2,5)]
C1=[[S[j][l]-K[j-2][l-2] for l in range(2,5)] for j in range(2,5)]
assert tilt_general(2,2,C1,K)==eABR/ex(A)
print({k:str(v) for k,v in res.items()})
with open("order_example_exact.json","w") as f:json.dump({k:str(v) for k,v in res.items()},f,indent=2)
