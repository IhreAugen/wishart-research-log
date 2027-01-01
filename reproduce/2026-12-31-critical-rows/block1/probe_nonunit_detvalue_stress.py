"""Exact stress of nonunit conditional determinant polynomial.
Structured high anisotropy, strong near-rank-one residual covariance.
Check derivative positive-root count, not coefficient signs alone.
"""
from probe_nonunit_detvalue import *
import sympy as sp

def main():
 r=random.Random(909);neg=[];n=0;roots=0;gridbad=0;g=sp.symbols('g')
 for p,h in [(2,1),(2,4),(2,8),(3,1),(3,4),(4,2),(5,1)]:
  count=160 if p+h<8 else 60
  for i in range(count):
   if i%2==0:
    L=[[r.choice([-100,-10,-1,0,1,10,100]) for _ in range(3)] for _ in range(2)]
   else:
    L=[[r.choice([10,100,1000]),r.randint(-2,2),r.randint(-10,10)],[0,r.randint(-10,10),r.randint(-10,10)]]
   z=[r.randint(-8,8) for _ in range(3)]
   C=[[100*z[j]*z[k]+int(j==k) for k in range(3)] for j in range(3)]
   P=coefficient(L,C,p,h);n+=1
   if any(v<0 for v in P[1:]):
    pol=sp.Poly(sum(sp.Rational(i*v)*g**(i-1) for i,v in enumerate(P) if i),g)
    num=int(pol.count_roots(0,sp.oo));roots+=num
    bad=[(str(g),str(derivative(P,g))) for g in [F(1,1000),F(1,100),F(1,10),F(1),F(10),F(100)] if derivative(P,g)<0]
    gridbad+=len(bad)
    neg.append(dict(p=p,h=h,L=L,C=C,coeff=list(map(str,P)),positive_root_count=num,bad=bad))
  print(p,h,n,len(neg),roots,gridbad,flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(fixtures=n,negative_coefficients=neg,negative_count=len(neg),derivative_positive_roots=roots,negative_grid_points=gridbad),indent=2)+'\n')
if __name__=='__main__':main()
