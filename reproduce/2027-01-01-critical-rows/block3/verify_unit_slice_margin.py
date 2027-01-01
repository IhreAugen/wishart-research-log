"""Exact coefficient-margin identity from Dec31 with PSD boundary checks,
and a test of the strict j>=1 gap needed for the new open strip."""
from pathlib import Path
import json,itertools
import sympy as s
p,nu,j=s.symbols('p nu j',positive=True)
a=1/p+(p+1)*j/(p*(nu+p));b=1/p+(p-1)*j/(p*(nu+p+j-1))
gap=1-p*(b-1+b*b*p/(a+(a-b)*p))
expected=j*(j+nu)*(p+1)**2/(j*j*(p+1)**2+j*(3*nu*p+2*nu+2*p*p-1)+(nu+p)*(nu+p-1))
assert s.factor(gap-expected)==0
assert s.factor(a-b-j*(j*p+j+2*nu+p-1)/(p*(nu+p)*(j+nu+p-1)))==0
# Verify margin at rational p, nu≥1, j>0, r endpoints and midpoints; not a numerical proof.
examples=[]
for pp,nn,jj in itertools.product(map(s.Rational,['1/100','1/12','1/4','49/100','1/2','3/2','4','20']),map(s.Rational,['1','3/2','2','7/2']),[0,1,2,10,100]):
 aa=a.subs({p:pp,nu:nn,j:jj});bb=b.subs({p:pp,nu:nn,j:jj});
 assert aa>=bb>0
 for f in [s.Rational(0),s.Rational(1,4),s.Rational(1,2),s.Rational(1)]:
  rr=pp*f;m=1-rr*(bb-1+bb*bb*rr/(aa+(aa-bb)*rr))
  assert m>=0 and (jj==0 or m>0)
  examples.append([str(pp),str(nn),jj,str(rr),str(m)])
print('Symbolic j-gap factorization exact; rational margins',len(examples),'including j=0 and positive j',flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(gap=str(s.factor(gap)),samples=examples),indent=2)+'\n')
