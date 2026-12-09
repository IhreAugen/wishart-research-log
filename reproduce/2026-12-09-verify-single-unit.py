"""Exact internal checks for the single-unit threshold note; Python + SymPy."""
from fractions import Fraction as F
from math import comb, factorial, prod
import sympy as s

def rf(x,k):
    return prod((x+i for i in range(k)), start=F(1))

def q(a,p,t):
    return prod(1+2*p/(a-i) for i in range(t))

ps=(F(1,9),F(1,3),F(7,8),F(1),F(4,3),F(2),F(11,3))
corners=0
for a in range(1,12):
    for p in ps:
        for j in range(a+1):
            for t in range(a-j+1):
                exact=sum((-1)**(j-i)*comb(j,i)*q(a,p,t+i) for i in range(j+1))
                assert exact==q(a,p,t)*rf(2*p,j)/prod(a-t-i for i in range(j))
                corners+=1

n,p,b=s.symbols('n p b')
alpha=b+p-1
u=alpha+p*n
D=b+p
expr=(u+(1+p)*(p-1)*alpha)*(D*u+(1+p)*n*((p+1)*n+2*b+p-1))-p*p*D*u*u
assert s.expand(expr-p*(p+1)**2*n*(n*n+(2*b+p-1)*n+b*alpha))==0
kernels=0
for a in range(2,12):
    b=F(a,2)
    for p in ps:
        alpha=b+p-1
        for n in range(20):
            def coeff(j,k):
                if k<j:return F(0)
                return rf(alpha+j,k-j)/(rf(b,k)*factorial(k-j))
            d=[(n+1)*coeff(j,n+1)-coeff(j,n) for j in range(3)]
            r0=(p-1)*alpha/(alpha+p*n)
            r2=n*((p+1)*n+2*b+p-1)/((b+p)*(alpha+p*n))
            common=rf(alpha,n)*(alpha+p*n)/(alpha*rf(b,n+1)*factorial(n))
            assert d==[common*r0,common,common*r2]
            kernels+=1

negative=0
for a in range(1,12):
    for p in ps:
        beta=[rf(2*p,j)/prod(a-i for i in range(j)) for j in range(a+1)]
        for j in range(1,30):
            rho=1-F(1,2**j); x=rho*rho
            M=sum(beta[k]*comb(a-1,k)*x**k for k in range(a))
            T=sum(beta[k+1]*comb(a-1,k)*x**k for k in range(a))/M
            L=p+(p-1)*T*x-T*T*x
            if L<0:break
        else:raise AssertionError((a,p))
        assert M>0 and rho<1 and T>0
        for h in [F(1,10),F(1),F(8),F(127,3)]:
            assert M*L*h/F(a,2)<0
        negative+=1

# An actual SPD counterexample, not just a derivative: a=k=l=1, p=h=1.
# Residual rho=3/4 gives T=2, opposite loads (sqrt(lambda),-3sqrt(lambda)/2).
# F(v)/M=(1+cv)(1+dv)+2(rho-sqrt(cd)*v)^2, M=1.
rho=F(3,4); lam=F(1,100); c=lam; d=lam*F(9,4); cross=lam*F(3,2)
L1=c+d-4*rho*cross; L2=c*d+2*cross**2
# w1=2, w2=4 for b=1/2 and h=1.
assert L1*2+L2*4==F(-223,10000)
print(f'corner identities: {corners}; Kummer coefficient checks: {kernels}; '
      f'square negative directions: {negative}; explicit SPD split: -223/10000')
