"""Exact coefficient and margin audit. Run from a publication checkout."""
from pathlib import Path
from fractions import Fraction as F
import runpy
import sympy as s

here=Path(__file__).resolve().parent
old=here/'2026-12-10-verify-planar.py'
if not old.exists():
    old=here.parent/'wishart_20261210'/'verify_planar.py'
z=runpy.run_path(str(old))
R=s.Rational
v,w,x,a,u,e,c,d,g=[z[key] for key in ('v','w','x','a','u','e','c','d','g')]
Q=z['G'].nth(2).subs(w,0)
Y,S,A,U,t=s.symbols('Y S A U t')
q_0=1+R(8,3)*e**2+R(8,15)*e**4
p=(70+252*e**2+56*e**4)/15
l=(80+344*e**2+80*e**4)/15
q=(88+412*e**2+130*e**4)/15
C=q+p
baseline=q_0+p*c*d+l*g*x+q*c*d*x*x
def reduce(poly):
    return s.rem(s.expand(poly.subs(d,1-c)),g*g-c*(1-c),g).expand()
assert reduce(Q.subs({a:0,u:0})-baseline)==0
D=4*C*q_0-l*l
assert s.expand(D-(1-e**2)*R(56,225)*(8*e**6+80*e**4+235*e**2+55))==0
assert s.expand(D-(1-e**2)*4*C*R(8,25)-(1-e**2)*R(8,1125)*(280*e**6+568*e**4+257*e**2+29))==0
delta=d*a*a+c*u*u
T=(R(8,3)+R(16,15)*e**2)+g*x*(R(32,15)+R(16,3)*e**2)
J=R(56,15)*c*d*(1+e**2)
F2=c*d*(R(196,15)+R(26,3)*e**2)
F1=-c*d*x*(R(52,3)*e**3+R(552,15)*e)-g*(R(16,3)*e**3+R(104,5)*e)-R(16,3)*e*g*delta
assert reduce(Q-baseline-J*(a*a+u*u)-T*delta-R(8,15)*delta**2-F2*a*a*u*u-F1*a*u)==0
assert R(1,4)*(R(52,3)+R(552,15))+R(1,2)*(R(16,3)+R(104,5)+R(16,3)) <30
assert R(8,25)-R(30,100)==R(1,50)
print("Exact: Q2 >= (1-e^2)/50 for |au| <= (1-e^2)/100; no sign restriction on x.")

# Two off-diagonal triangular orientations and one genuinely nontriangular case.
# Here x/a/u/e are integer numerators over 100; loads use (3,4)/5.
for x0,a0,u0,e0 in [(-50,0,30,65),(-50,30,0,65),(-48,25,2,45)]:
    det_minor=(10000-x0*x0-u0*u0)*(10000-a0*a0-e0*e0)-(x0*a0+u0*e0)**2
    assert 10000-x0*x0-u0*u0>0 and det_minor>0
    assert abs(a0*u0)*100<=10000-e0*e0
    for t0 in (0,1,2):
        M=[[10000*int(i==j) for j in range(5)] for i in range(5)]
        for i,row in enumerate([[x0,a0],[u0,e0],[0,0]]):
            for j,z0 in enumerate(row):
                M[i][3+j]=M[3+j][i]=100*z0
        lam=[60,0,0,80,0]
        M=[[z0+t0*lam[i]*lam[j] for j,z0 in enumerate(row)] for i,row in enumerate(M)]
        pred=z['G'].as_expr().subs({x:R(x0,100),a:R(a0,100),u:R(u0,100),e:R(e0,100),w:0,c:R(9,25),d:R(16,25),g:R(12,25),v:t0})
        assert F(z['moment'](M),10000**10)==F(43200*pred)
print("Cartesian Wick: nine additional negative-loading covariances/tilts.")
