"""General finite central polynomial when one determinant exponent is 2.
For (N, larger target width k, smaller width l<=k), integrate inactive
larger columns, then use a finite noncentral determinant-square polynomial
with l active columns and Wishart determinant tilt of the other target.
This program computes l=1,2,3 cases exactly, no arbitrary exponent fit.
"""
from collections import Counter,defaultdict
from itertools import combinations,permutations,product
from math import factorial,prod,comb
from functools import lru_cache
from pathlib import Path
import sympy as s
import json
def sign(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def determinant(N,l):
 D=defaultdict(int)
 for ix in combinations(range(N),l):
  terms=[]
  for p in permutations(range(l)):
   terms.append((tuple(sorted(i*l+j for i,j in zip(ix,p))),sign(p)))
  for a,ca in terms:
   for b,cb in terms:D[tuple(sorted(a+b))]+=ca*cb
 return {k:v for k,v in D.items() if v}
def noncentral_poly(N,l):
 D=determinant(N,l);mon=defaultdict(int)
 diag={i*l+i:i for i in range(l)}
 @lru_cache(None)
 def rowval(index,n):
  return [(m,comb(n,m)*prod(range(1,n-m,2))) for m in range(n+1) if (n-m)%2==0 and (index in diag or m==0)]
 for i,(a,ca) in enumerate(D.items()):
  for b,cb in list(D.items())[i:]:
   wt=ca*cb*(1 if a==b else 2)
   counts=Counter(a+b)
   if any(k not in diag and (n%2) for k,n in counts.items()):continue
   base=wt*prod(prod(range(1,n,2)) for k,n in counts.items() if k not in diag)
   ds=[rowval(kk,counts.get(kk,0)) for kk in diag]
   for term in product(*ds):
    exp=tuple(m for m,c in term)
    if any(e%2 for e in exp):
     # odd diagonal mean terms cancel, track explicitly.
     key=exp
    else:key=exp
    mon[key]+=base*prod(c for m,c in term)
 assert all(all(e%2==0 for e in k) for k,v in mon.items() if v)
 return {tuple(e//2 for e in k):v for k,v in mon.items() if v}

def basis_coeff(poly,xs):
 l=len(xs)
 e=[s.Integer(1)]+[sum(prod(t) for t in combinations(xs,i)) for i in range(1,l+1)]
 indices=list(combinations(range(l+1),2))+[(j,j) for j in range(l+1)]
 indices.sort()
 syms=s.symbols('h:'+str(len(indices)))
 diff=s.Poly(poly-sum(c*e[i]*e[j] for c,(i,j) in zip(syms,indices)),*xs)
 equations=[co for _,co in diff.terms()]
 res=s.solve(equations,syms,dict=True)
 assert len(res)==1 and len(res[0])==len(syms)
 return {(i,j):s.factor(res[0][c]) for c,(i,j) in zip(syms,indices)}
def square_tilt(N,l):
 q=s.symbols('q');d=N+2*q;xs=s.symbols('x:'+str(l));lam=s.symbols('r:'+str(l))
 raw=noncentral_poly(N,l);noncen=sum(c*prod(x**n for x,n in zip(xs,k)) for k,c in raw.items())
 coeff=basis_coeff(noncen,xs)
 print("noncentral N,l",N,l,coeff,flush=True)
 total=0;inds=[list(combinations(range(l),i)) for i in range(l+1)]
 for (i,j),coef in coeff.items():
  if coef==0:continue
  for I in inds[i]:
   for J in inds[j]:
    overlap=len(set(I)&set(J))
    # common principal minor to exponent two, rest each to exponent one
    moment=prod((d-r)*(d-r+2) for r in range(overlap))*prod(d-overlap-r for r in range(i-overlap))*prod(d-overlap-r for r in range(j-overlap))
    powers=[int(k in I)+int(k in J) for k in range(l)]
    total+=coef*moment*prod(lam[k]**powers[k]*(1-lam[k])**(2-powers[k]) for k in range(l))
 central=prod((N-r)*(N-r+2) for r in range(l))
 total=s.Poly(s.expand(total/central),*lam).as_expr()
 mat=basis_coeff(total,lam)
 print("central squared tilt N,l",N,l,mat,flush=True)
 return dict(N=N,l=l,noncentral={str(k):str(v) for k,v in coeff.items()},central_poly_basis={str(k):str(v) for k,v in mat.items()})
if __name__=='__main__':
 out=[square_tilt(N,l) for N,l in [(2,1),(3,2),(4,3)]]
 Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
