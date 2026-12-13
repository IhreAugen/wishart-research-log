"""Polar boundary direct-split certificate, independently replayed from the baseline G."""
import runpy
from pathlib import Path
from fractions import Fraction as F
import sympy as sp

root=Path(__file__).resolve().parent.parent
Z=runpy.run_path(str(Path(__file__).with_name('2026-12-10-verify-planar.py')))
R=sp.Rational
v=Z['v']
s,x,p=sp.symbols('s x p',real=True)
T0,T1,T2,P0,P1,P2=V=sp.symbols('T0 T1 T2 P0 P1 P2',real=True)
T=T0+T1*v+T2*v*v; P=P0+P1*v+P2*v*v; L=1+v+s*s*v*v
G=sp.Poly(L**2+R(8,3)*L*T+R(52,5)*L*P+R(8,15)*T*T+R(8,3)*T*P+P*P,v)
repl={k:Z[k.name].subs(Z['w'],0) for k in V}
repl[s]=Z['g']
def cd(expr):
    d,c,g=Z['d'],Z['c'],Z['g']
    return sp.rem(sp.expand(expr.subs(d,1-c)),g**2-c*(1-c),g)
assert all(cd(G.nth(j).subs(repl, simultaneous=True)-Z['G'].nth(j).subs(Z['w'],0))==0 for j in range(5))
orth=dict(zip(V,(2,1+2*s*x,s*s*(1+x*x),1,2*s*x,s*s*x*x)))
assert all(sp.expand(G.nth(j).subs(orth)-u)==0 for j,u in [
    (1,R(126,5)*(1+2*s*x)),
    (2,R(21,5)*((1+4*s*x)**2+6*s*s*(1-x*x))),
    (3,R(42,5)*s*s*(1+2*x*x+2*s*x*(2+x*x)))])
B=dict(zip((s,)+V,(R(1,2),2,2,R(1,2),1,1,R(1,4))))
speed=(4,3,R(1,2),4,3,R(1,2))
for j,lip in [(1,R(882,5)),(2,R(567,5)),(3,R(63,2))]:
    partial=[]
    for f in V:
        poly=sp.Poly(sp.diff(G.nth(j),f),*B)
        partial.append(sum(abs(a)*sp.prod(B[k]**n for k,n in zip(B,mon)) for mon,a in poly.terms()))
    assert sum(a*b for a,b in zip(partial,speed))==lip
    print('coefficient',j,'partials',partial,'Lipschitz',lip)

h=sp.symbols('h',positive=True)
A=[sp.rf(R(3,2)+h,j)/sp.rf(R(3,2),j)-1 for j in range(1,4)]
D=h*h+R(15,2)*h+R(71,4)
assert sp.cancel(A[1]**2/(A[0]*A[2])-R(7,5)*(h+4)**2/D)==0
assert sp.factor(R(84,59)*D-R(7,5)*(h+4)**2)==7*(h-11)**2/295

# radius 1/275; t=-2 s x. 21/5*((1-2t)^2+6(s^2-t^2/4))< L2/275 under Q2(C)<0.
delta=F(1,275); E=27*delta
lo,mid,hi=F(343,1000),F(58,100),F(657,1000)
assert E<(1-2*lo)**2 and hi==1-lo
f=lambda t:F(21,10)*t*t*(1-t)*(1-t+t*t)
# On [lo,1/2], f increases (differentiate; cubic factor decreasing to +3/8).
t=sp.symbols('t')
g=2-6*t+8*t*t-5*t**3
assert sp.diff(g,t)==-15*t*t+16*t-6 and sp.discriminant(sp.diff(g,t),t)<0 and g.subs(t,R(1,2))>0
mins=[f(lo)]
for l,r in ((F(1,2),mid),(mid,hi)):
    mins.append(F(21,10)*l*l*(1-r)*F(3,4)-F(7,5)*(2*r-1)*E)
q1=F(126,5)*(1-hi)-F(882,5)*delta
q3=min(mins)-F(63,2)*delta
q2=F(567,5)*delta
assert q1>8 and q3>F(11,1000) and q2<F(413,1000)
assert F(413,1000)**2 < F(59,21)*8*F(11,1000)
print('exact radius',delta,'Q1 lower',q1,'Q3 lower',q3,'negative-Q2 magnitude upper',q2)
# Actual near-boundary strict-contraction example: R diag(999,997)/1000 with rational rotation.
den=5000
C=[[ -3*999,-4*997],[4*999,-3*997]]
assert F(997,1000)>1-delta
assert abs(C[0][1]*C[1][0])*100>den**2-C[1][1]**2
M0=[[den**2*int(i==j) for j in range(5)] for i in range(5)]
for i in range(2):
 for j in range(2):
    M0[i][j+3]=M0[j+3][i]=den*C[i][j]
l=[3000,0,0,4000,0]
for v0 in range(5):
    M=[[M0[i][j]+v0*l[i]*l[j] for j in range(5)] for i in range(5)]
    pred=Z['G'].as_expr().subs({Z['w']:0,Z['x']:R(C[0][0],den),Z['a']:R(C[0][1],den),
      Z['u']:R(C[1][0],den),Z['e']:R(C[1][1],den),Z['g']:R(12,25),
      Z['c']:R(9,25),Z['d']:R(16,25),v:v0})
    assert F(Z['moment'](M),(den**2)**10)==F(43200*pred)
print('Five Cartesian Wick checks for a new anisotropic near-polar contraction')
