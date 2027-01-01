"""Independent raw real Wick and uniform-circle moments for the centered spectral counterexample."""
import sympy as S
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import json,math
s,t,u,v=S.symbols('s t u v')
E=S.symbols('e0:6')
L=((0,-1),(1,0),(-1,-1));c=(-1,1,1)
P=S.Poly(S.prod((s*(a*u-b*v)+E[j])**2+(t*(a*v+b*u)+E[3+j])**2 for j,(a,b) in enumerate(L)),u,v,*E)
@lru_cache(None)
def circ(a,b):
    if a%2 or b%2:return F(0)
    a//=2;b//=2
    return F(math.factorial(2*a)*math.factorial(2*b),4**(a+b)*math.factorial(a)*math.factorial(b)*math.factorial(a+b))
def poly(C):
    @lru_cache(None)
    def wick(a):
        if sum(a)%2:return F(0)
        if not sum(a):return F(1)
        i=next(i for i in range(3) if a[i]);a1=list(a);a1[i]-=1
        z=F(0)
        for j in range(3):
            if a1[j]:
                b=a1.copy();b[j]-=1;z+=a1[j]*C[i][j]*wick(tuple(b))
        return z
    out=0
    for k,co in P.terms():
        m=circ(*k[:2])*wick(k[2:5])*wick(k[5:])
        if m:out+=S.Rational(m.numerator,m.denominator)*co
    return S.expand(out)
def main():
    old=json.loads(Path(__file__).with_name('centered_spectral_counterexample.json').read_text())
    x,y=S.symbols('x y')
    for v0 in old:
        C=[[F(z) for z in r] for r in v0['cov']]
        H=S.expand(poly(C).subs({s:S.sqrt(x),t:S.sqrt(y)}))
        assert S.expand(H-S.sympify(v0['poly']))==0
        assert S.diff(H,x).subs({x:S.Rational(1,4),y:1})==S.Rational(v0['eigenvalue_slope'])
    H=S.sympify(old[1]['poly']);sym,rem,gens=S.symmetrize(H,[x,y],formal=True);assert rem==0
    g,E=S.symbols('g E');D=S.Poly(S.expand(sym.subs({gens[0][0]:2*g+E,gens[1][0]:g*g})),E)
    Hgap=S.expand(sum(co*2**j[0]*math.factorial(j[0]) for j,co in D.terms()))
    assert Hgap==2*g**3+S.Rational(81,10)*g**2+S.Rational(53127,1250)*g+S.Rational(53553301,125000)
    print('4 exact full spectral polynomials and conditional determinant-value polynomial match independent real Gaussian circle/Wick calculation.')
if __name__=='__main__':main()
