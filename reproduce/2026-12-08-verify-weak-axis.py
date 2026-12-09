"""Exact certificate of a quadratic tilt coefficient in the weaker-axis regime."""
from fractions import Fraction as F
from math import comb
import sympy as s

t,b,v,y,x=s.symbols('t b v y x')
j,b0,g=s.Rational(8,3),s.Rational(52,5),s.Rational(8,15)

def curve(S,T0,T1,T2,P0,P1,P2):
    return 1+2*S+j*(T2+T1+S*T0)+b0*(P2+P1+S*P0)+g*(T1**2+2*T0*T2)+j*(T0*P2+T1*P1+T2*P0)+P1**2+2*P0*P2

P=s.expand(60*curve(v*v/4,t*t+b,t*t+(b-t*t)*v*v-t*v,v*v*(1+b)/4,t*t*b,-b*t*v,v*v*b/4))
D=b-t*t
displayed=(60+160*t*t+32*t**4
    +(-160*b*t**3-624*b*t-64*t**3-160*t)*v
    +(130*b*b*t*t+56*b*b+476*b*t*t+412*b-64*t**4-72*t*t+70)*v*v
    -t*(160*b+64)*D*v**3+32*D*D*v**4)
assert s.Poly(P-displayed,t,b,v).is_zero

# Pull back to unit boxes and convert the monomial coefficients directly.
unit=P.subs(b,t*t+(1-t*t)*y)-s.Rational(7,4)*(1-t)
def bernstein(poly, degrees):
    A=dict(poly.terms())
    for axis,d in enumerate(degrees):
        B={}
        for p,c in A.items():
            for k in range(p[axis],d+1):
                index=p[:axis]+(k,)+p[axis+1:]
                B[index]=B.get(index,F(0))+F(c)*F(comb(k,p[axis]),comb(d,p[axis]))
        A=B
    return A
m=[]
h=s.Rational(1,2); q=s.Rational(1,4)
for t0,t1 in [(0,h),(h,1)]:
    for v0,v1 in [(0,q),(q,h),(h,1)]:
        f=unit.subs({t:t0+(t1-t0)*t,v:v0+(v1-v0)*v},simultaneous=True)
        B=bernstein(s.Poly(f,t,y,v),(6,2,4))
        assert len(B)==105
        assert all(c>=0 for c in B.values())
        m.append(min(B.values()))
print('Bernstein minima on 6 boxes:', ', '.join(map(str,m)))

# Rational nonaligned width-three loading, but smaller right axis on width two.
D=s.Matrix([[-12,12],[9,16],[0,0]])/25
a,beta=(D.T*D)[0,0],(D.T*D)[1,1]
assert s.Rational(0)<a<beta<1 and (D.T*D)[1,0]==0
c,d=s.Rational(1,5),s.Rational(4,5); S=c*d; z=2*s.sqrt(S)
r,u=D[0,0],D[0,1]
T0,P0=a+beta,a*beta
T1=c*(a+beta-r*r-u*u)+d*beta+z*r
P1=c*(a*beta-beta*r*r-a*u*u)+z*beta*r
T2=S*(1+beta-u*u);P2=S*(beta-u*u)
L=1+x+S*x*x;T=T0+T1*x+T2*x*x;Pp=P0+P1*x+P2*x*x
G=s.Poly(L*L+j*L*T+b0*L*Pp+g*T*T+j*T*Pp+Pp*Pp,x)
assert G.nth(2)==curve(S,T0,T1,T2,P0,P1,P2)
assert G.nth(2)>s.Rational(7,240)*(1-s.sqrt(a))
print('Fixture coefficients (ascending in tilt):', [G.nth(k) for k in range(5)])
