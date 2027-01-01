"""Independent exact rational row-complement determinant and PSD-shift checks.
Also verifies the rank restriction and quadratic trace sufficient condition.
"""
from pathlib import Path
from itertools import combinations
import json
import sympy as s
import numpy as np
rng=np.random.default_rng(20270103)
rows=[];subsets=[];traces=[]
for N in range(2,8):
 for r in range(1,N+1):
  for trial in range(3):
   while True:
    F=s.Matrix(rng.integers(-3,4,size=(r-1,N)).tolist()) if r>1 else s.zeros(0,N)
    if F.rank()==r-1:break
   Y=s.Matrix(rng.integers(-3,4,size=(N-r+1,N)).tolist())
   K=s.Matrix.hstack(*F.nullspace())
   L=s.Matrix.vstack(F,Y);lhs=(L.det())**2
   # arbitrary rational null basis K: use Gram denominator instead of orthonormalizing.
   rhs=(F*F.T).det() * ((Y*K).T*(Y*K)).det()/(K.T*K).det()
   assert lhs==rhs,(N,r,trial)
   rows.append([N,r,trial,str(lhs)])
for M in range(1,7):
 for k in range(1,7):
  for trial in range(2):
   B=s.Matrix(rng.integers(-3,4,size=(M,k)).tolist())
   d=list(map(int,rng.integers(0,4,size=k)));A=s.diag(*d);G=B.T*B
   direct=(G+A).det();total=s.Integer(0);nonzero=0
   for n in range(k+1):
    for I in combinations(range(k),n):
     term=s.prod(d[j] for j in range(k) if j not in I)*G.extract(I,I).det()
     if n>M: assert term==0
     if term:nonzero+=1
     total+=term
   assert total==direct;subsets.append([M,k,trial,str(direct),nonzero])
for M in range(2,8):
 for ell in range(1,M):
  for extra in [1,3]:
   D=M+extra
   V=s.Matrix(rng.integers(-2,3,size=(D,ell-1)).tolist()) if ell>1 else s.zeros(D,0)
   if V.rank()!=ell-1: continue
   P=s.eye(D)-V*(V.T*V).inv()*V.T if ell>1 else s.eye(D)
   T=P[:M,:M];assert s.trace(T)>=M-ell+1>=2
   assert P*P==P and P.T==P
   # Direct symbolic quadratic Laplacian identity at a rational y vector.
   z=s.Matrix(rng.integers(-4,5,size=(D,1)).tolist());Ep=s.Rational(2,7);c=s.Rational(3,5)
   Vq=Ep+c*(P*z).dot(P*z);alpha=(P*z)[:M,0];lap=2*c*s.trace(T)/Vq-4*c*c*alpha.dot(alpha)/Vq**2
   lb=(2*c*(s.trace(T)-2)*Vq+4*c*Ep)/Vq**2
   assert lap>=lb>=0;traces.append([M,ell,extra,str(s.trace(T)),str(lap),str(lb)])
print('Fixed row projection:',len(rows),'exact identities. Shift expansion:',len(subsets),'exact identities. Projection trace/gradient:',len(traces),'cases')
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(row_complement=rows,shift_expansion=subsets,projection_traces=traces),indent=2)+'\n')
