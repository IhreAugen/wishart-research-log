"""Exact symbolic inequalities and independent Cartesian Wick spots."""
import sympy as s
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations

R=s.Rational
v,w,x,a,u,e,c,d,g=s.symbols('v w x a u e c d g')
j,b,k=R(8,3),R(52,5),R(8,15)
S=c*d
L=1+v+S*v**2
T0=x*x+a*a+u*u+e*e+w
T1=c*(u*u+e*e+w)+d*(a*a+e*e)+2*g*x
T2=S*(1+e**2)
P0=(x*e-a*u)**2+(a*a+e*e)*w
P1=c*e**2*w+2*g*e*(x*e-a*u)
P2=S*e**2
T=T0+T1*v+T2*v**2
P=P0+P1*v+P2*v**2
G=s.Poly(L*L+j*L*T+b*L*P+k*T*T+j*T*P+P*P,v)
F0=a*a+e*e
qds=[s.diff(G.nth(i),w) for i in range(5)]
assert all(s.expand(A-B)==0 for A,B in zip(qds,(
    j+b*F0+2*k*T0+j*(P0+T0*F0)+2*P0*F0,
    j*(1+c)+b*(F0+c*e**2)+2*k*(c*T0+T1)+j*(P1+T0*c*e**2+c*P0+T1*F0)+2*(F0*P1+P0*c*e**2),
    c*(R(32,5)-R(56,15)*c+(R(424,15)-R(84,5)*c)*e**2+(R(22,3)-R(14,3)*c)*e**4
       +(R(212,15)+R(22,3)*e**2)*d*a*a+c*(R(16,15)+R(8,3)*e**2)*u*u
       +2*c*(e**4+j*e**2+k)*w
       +g*((4*e**4+R(32,3)*e**2+R(32,15))*x-(4*e**3+R(16,3)*e)*a*u)),
    c*d*(c*(R(14,3)*e**4+R(84,5)*e**2+R(56,15))),
    0
)) if A!=qds[2])
# For the quadratic coefficient the displayed derivative uses c+d=1.
q2_expected=c*(R(32,5)-R(56,15)*c+(R(424,15)-R(84,5)*c)*e**2+(R(22,3)-R(14,3)*c)*e**4
       +(R(212,15)+R(22,3)*e**2)*d*a*a+c*(R(16,15)+R(8,3)*e**2)*u*u
       +2*c*(e**4+j*e**2+k)*w
       +g*((4*e**4+R(32,3)*e**2+R(32,15))*x-(4*e**3+R(16,3)*e)*a*u))
assert s.expand((qds[2]-q2_expected).subs(d,1-c))==0

b1=R(8,5)-R(8,3)*e+R(86,15)*e**2
assert s.expand(b1-(R(4,15)+R(22,5)*e**2)-R(4,3)*(1-e)**2)==0
b2=R(8,5)-R(8,3)*e+R(92,15)*e**2-2*e**3+R(2,3)*e**4
assert s.expand(b2-(R(4,15)+R(14,5)*e**2+R(2,3)*e**4)-R(4,3)*(1-e)**2-2*e**2*(1-e))==0
Y=s.symbols('Y')
# e=0: derivative from T1≥−1, increasing remainder and T0, P0.
for symbol,other,coeff in [(a,u,d),(u,a,c)]:
    v1=s.diff(G.nth(2),symbol).subs({e:0,w:0})/(2*symbol)
    rhs=coeff*(j+2*k*(c*u*u+d*a*a+2*g*x))+(j+2*k)*S+(b+j)*S*other**2
    assert s.cancel(v1-rhs)==0
assert s.expand(G.nth(2).subs({e:0,a:0,u:0,w:0,g*g:S})-(1+R(14,3)*S+R(16,3)*g*x+R(88,15)*S*x*x)).subs(g**2,S)==0
assert s.expand(1+R(16,3)*Y+R(158,15)*Y**2-R(77,237)-R(158,15)*(Y+R(20,79))**2)==0
print("Exact symbolic: five slopes, two positive envelopes, off-diagonal complement-zero bound")

# Independent Cartesian Wick evaluator in 3 rows and 5 columns.
def mul(A,B):
    C={}
    for x0,a0 in A.items():
        for x1,a1 in B.items():
            C[x0+x1]=C.get(x0+x1,0)+a0*a1
    return {n:z for n,z in C.items() if z}
def det(rows,cols):
    C={}
    for p in permutations(range(len(rows))):
        sign=(-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
        C[sum(5**(5*r+cols[p[i]]) for i,r in enumerate(rows))]=sign
    return C
def square(A):return mul(A,A)
left=square(square(det(range(3),[0,1,2])))
right={}
for rs in combinations(range(3),2):
    for n0,z in square(det(rs,[3,4])).items():right[n0]=right.get(n0,0)+z
P_cart=mul(left,square(right))
assert len(P_cart)==5040
def moment(C):
    @lru_cache(None)
    def W(r,n):
        if not n:return 1
        ct=[(n//5**i)%5 for i in range(5)];i=next(j for j in range(5) if ct[j]);ct[i]-=1
        return sum(k*C[i][j]*W(r,n-5**i-5**j) for j,k in enumerate(ct) if k and C[i][j])
    return sum(m*W(0,n%5**5)*W(1,n//5**5%5**5)*W(2,n//5**10) for n,m in P_cart.items())
forks=[(-3,4,-2,5,1,3,4),(-4,4,1,0,3,3,4),(3,-2,4,4,2,4,3)]
n=0
for x0,a0,u0,e0,w0,p,q in forks:
    for w1 in (0,w0):
        for v0 in (0,1,2):
            C=[[400*(row==col) for col in range(5)] for row in range(5)]
            for i,row in enumerate([[x0,a0],[u0,e0],[w1,0]]):
                for j0,z in enumerate(row):C[i][3+j0]=C[j0+3][i]=20*z
            lam=[4*p,0,0,4*q,0]
            C=[[z+v0*lam[i]*lam[j0] for j0,z in enumerate(row)] for i,row in enumerate(C)]
            val=F(moment(C),400**10)
            predicted=G.as_expr().subs({x:R(x0,20),a:R(a0,20),u:R(u0,20),e:R(e0,20),
            w:R(w1,20)**2,c:R(p*p,25),d:R(q*q,25),g:R(p*q,25),v:v0})
            assert val==F(43200*predicted)
            n+=1
print(f"Cartesian Wick: {n} exact covariances and scalar tilts")
