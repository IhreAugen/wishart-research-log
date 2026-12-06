import itertools as it
import sympy as S
from collections import Counter
from math import comb
a,p,E,D,C,s=S.symbols('a p E D C s')
# Evaluate tilted Y moment, dividing by the untilted marginal Y moment.
# Third Taylor coefficient after choosing order k of the binomial term.
tilted=sum(S.ff(p,k)/S.factorial(k)*(-2*C**2/D)**k*s**k*
           sum(S.rf(a/2+k,j)/S.factorial(j)*(-2*E*s)**j for j in range(4-k))
           for k in range(4))
Q=S.expand(-6*D**3*tilted).coeff(s,3)
expected=sum(8*comb(3,k)*S.rf(a/2+k,3-k)*S.ff(p,k)*E**(3-k)*D**(3-k)*C**(2*k) for k in range(4))
assert S.expand(Q-expected)==0
A,t,v,y,h=S.symbols('A t v y h')
Q=S.Poly(((1+y)*Q.subs({a:S.Rational(8,3)+A,p:4+t,E:1+y+h,D:1+y,C:y-v/2})).expand(),y,h,A,t,v)
def bern(n):
    grid=[S.Rational(i,max(1,n)) for i in range(n+1)]
    mat=S.Matrix([[comb(n,j)*x**j*(1-x)**(n-j) for j in range(n+1)] for x in grid])
    return grid,mat,mat.inv()
counts=Counter(); mins={}
for j,m,k in it.product(range(8),range(4),range(4)):
    coeff=sum(c*t**b*v**f for (jj,mm,kk,b,f),c in Q.terms() if (j,m,k)==(jj,mm,kk))
    n=3-m
    if j>7-m:
        assert coeff==0
        continue
    assert S.degree(coeff,t)<=n and S.degree(coeff,v)<=2*n
    gx,Bx,Ix=bern(n); gy,By,Iy=bern(2*n)
    vals=S.Matrix([[S.sympify(coeff).subs({t:x,v:z}) for z in gy] for x in gx])
    cert=Ix*vals*Iy.T
    assert Bx*cert*By.T==vals
    for c in cert:
        assert c>=0
        counts['positive' if c else 'zero']+=1
    if j in (0,7) and m==0 and k==0:
        assert min(cert)>0
        mins[j]=min(cert)
print('PASS',dict(counts),'strict endpoint-power minima',mins)
