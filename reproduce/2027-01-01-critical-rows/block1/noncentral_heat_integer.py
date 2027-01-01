"""Heat recurrence for any integer determinant power (noncentral Gram moment).
Represents polynomials in elementary minors; all transition coefficients
nonnegative. This computes moments, not conditional product positivity.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
import json
from noncentral_heat_recurrence import moment
def step(P,N,l):
 Q=defaultdict(F)
 for I,v in P.items():
  for r,i in enumerate(I):
   if i:
    J=I[:r]+(i-1,)+I[r+1:]
    Q[tuple(sorted(J))]+=v*2*(N-i+1)*(l-i+1)
  for r,s in combinations(range(len(I)),2):
   i,j=I[r],I[s]
   for b in range(min(i,j)):
    a=i+j-1-b
    if a>l:continue
    J=list(I);J[r]=a;J[s]=b
    Q[tuple(sorted(J))]+=v*8*(a-b)
 return dict(Q)
def heat(N,l,p):
 P={(l,)*p:F(1)};R=defaultdict(F,P)
 for k in range(1,p*l+1):
  P={I:v/(2*k) for I,v in step(P,N,l).items()}
  for I,v in P.items():R[I]+=v
 return dict(R)
if __name__=='__main__':
 out=[]
 for l in range(1,11):
  for p in range(1,5):
   N=l+1;P=heat(N,l,p)
   assert P[(0,)*p]==prod(N-j+2*i for j in range(l) for i in range(p))
   assert all(v>0 for v in P.values())
   if p==2:assert P==moment(N,l)
   out.append(dict(N=N,l=l,p=p,terms=len(P),central=str(P[(0,)*p])))
 # noncentral chi-square integer power exact polynomial (scalar case)
 from math import comb
 for N in range(1,7):
  for p in range(1,9):
   P=heat(N,1,p)
   for k in range(p+1):
    assert P[(0,)*(p-k)+(1,)*k]==comb(p,k)*prod(N+2*(k+j) for j in range(p-k))
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
 print("PASS",len(out),"matrix identity/central moment replays; 48 scalar noncentral polynomial checks")
