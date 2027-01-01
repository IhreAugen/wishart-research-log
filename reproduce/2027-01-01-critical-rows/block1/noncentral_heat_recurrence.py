"""Exact heat-polynomial recurrence for arbitrary active determinant-square width.
Starting from e_l^2 and applying exp(Delta/2), use elementary minors and
the positive generating-function gradient identity. No raw Wick enumeration.
"""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import json,ast
def add(P,i,j,v,l):
 if v and 0<=i<=l and 0<=j<=l:P[tuple(sorted((i,j)))]+=v
def laplace(P,N,l):
 Q=defaultdict(F)
 for (i,j),v in P.items():
  if i:add(Q,i-1,j,v*2*(N-i+1)*(l-i+1),l)
  if j:add(Q,i,j-1,v*2*(N-j+1)*(l-j+1),l)
  for b in range(min(i,j)):
   a=i+j-1-b
   add(Q,a,b,v*8*(a-b),l)
 return dict(Q)
def moment(N,l):
 P={(l,l):F(1)};R=defaultdict(F,P)
 # Each Laplacian lowers total elementary index by one.
 for k in range(1,2*l+1):
  P={ij:v/F(2*k) for ij,v in laplace(P,N,l).items()}
  for ij,v in P.items():R[ij]+=v
 return dict(R)
if __name__=='__main__':
 raw=json.loads(Path('central_squared_general.json').read_text())+[json.loads(Path('central_squared_l4.json').read_text())]
 for x in raw:
  actual=moment(x['N'],x['l']);expect={ast.literal_eval(k):F(v) for k,v in x['noncentral'].items()}
  assert actual==expect,(x,actual)
 checks=[]
 for l in range(1,21):
  N=l+1;P=moment(N,l)
  central=F(1)
  for i in range(l):central*= (N-i)*(N-i+2)
  assert P[0,0]==central and all(v>0 for v in P.values())
  checks.append(dict(N=N,l=l,coefficients=len(P),central=str(central)))
 Path(__file__).with_suffix('.json').write_text(json.dumps(checks,indent=2)+'\n')
 print('PASS recurrence vs 4 raw exact polynomials; structural central checks through l=20')
