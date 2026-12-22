"""Exact finite checks for the 2026-12-22 log; no simulation or data."""
from fractions import Fraction as F
from math import comb, factorial, prod
def triple(q,a2,b2,c,ab):
    return c*c+q*(a2+b2+4*ab*c)+2*q*(q-1)*ab*ab
def det(a2,b2,c,ab):
    return 1-a2-b2-c*c+2*ab*c
q=F(2); a=F(3,7); c=F(-3,5)
m=triple(q,a*a,a*a,c,a*a)
assert det(a*a,a*a,c,a*a)==F(64,1225)
assert 1+2*m==F(101803,60025)
assert 1 < 1+2*m < min(1+2*c*c, 1+2*q*a*a)
# Independent exact Gaussian Wick recursion for the q=2 fixture.
cov=[[1,a,a],[a,1,c],[a,c,1]]
def wick(labels):
    if not labels:return F(1)
    return sum(cov[labels[0]][labels[j]]*wick(labels[1:j]+labels[j+1:])
               for j in range(1,len(labels)))
assert wick((0,0,0,0,1,1,2,2))/3==1+2*m
cnt=0
for i in range(1,401):
    s=F(i,1604); t=1-2*s; q=t*t/s
    assert q>1
    eps=s*(1-4*s)/4; c=-t+eps
    m=triple(q,s,s,c,s)
    assert det(s,s,c,s)>0 and m<min(c*c,q*s)
    cnt+=1
grid=0
for q in (F(1,20),F(1,4),F(1,2),F(17,20),F(1)):
    for a in (F(j,20) for j in range(21)):
        for b in (F(j,20) for j in range(21)):
            for c in (F(j,20) for j in range(-20,21)):
                if det(a*a,b*b,c,a*b)>0:
                    assert triple(q,a*a,b*b,c,a*b)>=min(c*c,q*a*a,q*b*b)
                    grid+=1
# 2D chi-square coupled moments: use independent coordinates and real Wick.
def gm(k):
    return prod(range(1,k,2)) if k%2==0 else 0
rho, sig=F(3,5),F(4,5)
def scalar(i,j):
    # E[G^(2i) (rho G + sig E)^(2j)]
    return sum(comb(2*j,k)*rho**(2*j-k)*sig**k*gm(2*i+2*j-k)*gm(k)
               for k in range(2*j+1))
p,q=2,3
v=sum(comb(p,i)*comb(q,j)*scalar(i,j)*scalar(p-i,q-j)
      for i in range(p+1) for j in range(q+1))
v2=2**(p+q)*factorial(p)*factorial(q)*sum(
    comb(p,k)*comb(q,k)*rho**(2*k) for k in range(min(p,q)+1))
assert v==v2
C=3*v
chi3_5=prod(range(3,12,2))
cov_limit=10*chi3_5*C
print(f"PASS: {cnt} strict SPD adaptive counterexamples; {grid} exact positive-grid checks")
print(f"PASS: strong-loading fixture C={C}, leading covariance={cov_limit}")
