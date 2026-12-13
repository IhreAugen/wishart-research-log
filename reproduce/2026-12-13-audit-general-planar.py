"""Independent fixed-box exact replay, and Cartesian Wick checks in 2 and 3 rows."""
import runpy
from pathlib import Path
from itertools import product
from functools import lru_cache
from fractions import Fraction
from math import comb
import sympy as sp

r=sp.Rational
j,b,k=r(8,3),r(52,5),r(8,15)
v,S=sp.symbols('v S')
T0,T1,T2,P0,P1,P2=sp.symbols('T0 T1 T2 P0 P1 P2')
L,T,P=1+v+S*v*v,T0+T1*v+T2*v*v,P0+P1*v+P2*v*v
qs=sp.Poly(L*L+j*L*T+b*L*P+k*T*T+j*T*P+P*P,v)
assert sp.diff(qs.nth(1),T0)==j+2*k*T1+j*P1
assert sp.diff(qs.nth(2),T1)==j+2*k*T1+j*P1
assert sp.diff(qs.nth(1),T1)==j+2*k*T0+j*P0
assert sp.diff(qs.nth(2),T0)==j*S+2*k*T2+j*P2
assert sp.diff(qs.nth(3),T1)==j*S+2*k*T2+j*P2
x,s,e,B=sp.symbols("x s e B")
t=2*s*x
baseline=qs.nth(2).subs({T0:x*x,T1:t,T2:S,P0:0,P1:0,P2:0},simultaneous=True)
assert sp.expand((baseline-(1+r(14,3)*S+j*t+r(22,15)*t*t)).subs(S,s*s))==0
assert sp.expand(1+j*x+r(79,30)*x*x-(r(77,237)+r(79,30)*(x+r(40,79))**2))==0
sub=dict(zip((S,T0,T1,T2,P0,P1,P2),(s*s,(x+e)**2+2*B,2*s*(x*(1+e)+B)+e*e,
                   s*s*(1+e*e),B*B,-2*s*e*B,s*s*e*e)))
z,u,w=sp.symbols("z u w")
m=(1-B)*(2*u-1);n=(1+B)*(2*w-1)
cases={
 (1,0):[""], (2,0):[""], (3,0):[""],
 (1,1):["0","1000","10010","1001100","1001101","100111","101","11"],
 (2,1):["000","001","01","100","101","11"], (3,1):[""]}
def box(path):
    lo=[r(0)]*4;hi=[r(1)]*4
    for i,a in enumerate(path):
        j0=i%4; mid=(lo[j0]+hi[j0])/2
        if a=='0': hi[j0]=mid
        else:lo[j0]=mid
    return lo,hi

def coeff_min(poly,path):
    vs=(z,B,u,w);deg=poly.degree_list()
    lo,hi=box(path)
    # Local transformed POWER coefficients, then tensor binomial ratio.
    shifted=sp.Poly(poly.as_expr().subs({k:l+(h-l)*k for k,l,h in zip(vs,lo,hi)},simultaneous=True),*vs)
    src=shifted.terms()
    ans=None
    for ix in product(*(range(n+1) for n in deg)):
        val=sum(c*sp.prod(r(comb(a,b),comb(d,b)) for a,b,d in zip(ix,y,deg))
                for y,c in src if all(a>=b for a,b in zip(ix,y)))
        ans=val if ans is None else min(ans,val)
    return ans,sp.prod(d+1 for d in deg)

N=0
for (i,a),paths in cases.items():
    assert sum(r(1,2**len(p)) for p in paths)==1
    assert all(not q.startswith(p) for p in paths for q in paths if p!=q)
    f=qs.nth(i).subs(sub,simultaneous=True)
    if i==2:f-=(1-B)/1000
    poly=sp.Poly(f.subs({s:(z+a)/4,x:(m-n)/2,e:(m+n)/2},simultaneous=True),z,B,u,w)
    out=[coeff_min(poly,path) for path in paths]
    assert min(x0 for x0,_ in out)>=0
    N+=sum(c for _,c in out)
    print(i,a,[(p,str(t0)) for p,(t0,_) in zip(paths,out)],flush=True)
assert N==4975
print("Independent fixed-box certificate: 18 boxes, 4975 rational Bernstein coefficients.")

# Compare the complete tilt polynomial with Cartesian Wick on an interior folded case.
path=Path(__file__).with_name('2026-12-10-verify-planar.py')
if not path.exists():path=Path(__file__).resolve().parents[1]/'wishart_20261210/verify_planar.py'
Z=runpy.run_path(str(path))
for D in [[[-6,3],[2,7]],[[5,-4],[1,5]], [[-7,-5],[4,8]]]:
    C=sp.Matrix(D)/15
    assert all(v0>0 for v0 in [(sp.eye(2)-C.T*C)[0,0],(sp.eye(2)-C.T*C).det()])
    p,q=3,4; U=[3*p,0,0,3*q,0]
    for v0 in range(5):
        A=[[225*int(j0==i) for j0 in range(5)] for i in range(5)]
        for i in range(2):
            for l in range(2):A[i][3+l]=A[3+l][i]=15*D[i][l]
        A=[[x0+v0*U[i]*U[l] for l,x0 in enumerate(row)]for i,row in enumerate(A)]
        val=Fraction(Z['moment'](A),225**10)
        repl={Z['x']:C[0,0],Z['a']:C[0,1],Z['u']:C[1,0],Z['e']:C[1,1],
              Z['w']:0,Z['c']:r(9,25),Z['d']:r(16,25),Z['g']:r(12,25),Z['v']:v0}
        assert val==Fraction(43200*Z['G'].as_expr().subs(repl))
print("15 new exact Cartesian Wick tilted moments, both determinant signs.")

# Explicit SPD two-row counterexample at h=1; order columns A1,A2,B1,B2,Z.
# Residual A–B cross block (99/100)I; loading (1/10,0,-1/10,0).
R=sp.eye(5);R[0,2]=R[2,0]=R[1,3]=R[3,1]=r(99,100)
ell=sp.Matrix([r(1,10),0,-r(1,10),0,0])
C=R+ell*ell.T
for i in range(4):C[i,4]=C[4,i]=ell[i]
assert all(C[:i,:i].det()>0 for i in range(1,6))
t0,t1=sp.symbols('t0 t1')
def row(*ix):
    return tuple(ix.count(i) for i in range(5))
@lru_cache(None)
def wick(ex):
    if not any(ex):return sp.Integer(1)
    i=next(k for k,v0 in enumerate(ex) if v0)
    Y=list(ex);Y[i]-=1;out=0
    for l,n in enumerate(Y):
        if n:
            Y[l]-=1
            out+=n*C[i,l]*wick(tuple(Y))
            Y[l]+=1
    return out
gap=0
for i,h in product(range(5),repeat=2):
    l=row(*([0]*(4-i)+[1]*i+[2]*(4-h)+[3]*h))
    u=row(*([1]*(4-i)+[0]*i+[3]*(4-h)+[2]*h))
    tl=l[:-1]+(2,);tu=u[:-1]+(2,)
    gap+=(-1)**(i+h)*comb(4,i)*comb(4,h)*(wick(tl)*wick(u)+wick(l)*wick(tu)-2*wick(l)*wick(u))
assert gap<0
print("Explicit SPD two-row h=1 covariance:",gap)
