"""Exact QR-diagonal counterexample using block1's independently replayed spectral polynomial."""
import sys,json,math
from pathlib import Path
from fractions import Fraction as F
import sympy as S
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"block1"))
from centered_spectral_counterexample import evaluate,c
x,y,b=S.symbols('x y b')
out=[]
for k,d in [(3,F(0)),(3,F(1,100))]:
    C=[[2*k*c[i]*c[j]+d*(i==j) for j in range(3)] for i in range(3)]
    H,*_=evaluate(C)
    P,rem,variables=S.symmetrize(H,[x,y],formal=True)
    assert rem==0
    e1,e2=[v[0] for v in variables]
    qr=S.Poly(P.subs({e1:x+y+b,e2:x*y}),b)
    avg=S.expand(sum(coef*math.prod(range(1,2*deg[0],2)) for deg,coef in qr.terms()))
    derivative=S.diff(avg,x).subs({x:S.Rational(1,4),y:4})
    difference=avg.subs({x:S.Rational(26,100),y:4})-avg.subs({x:S.Rational(25,100),y:4})
    assert derivative<0 and difference<0
    out.append(dict(delta=str(d),cov=[[str(z) for z in row] for row in C],spectral=str(P),qr_poly=str(avg),derivative=str(derivative),difference=str(difference)))
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+"\n")
print(out)
