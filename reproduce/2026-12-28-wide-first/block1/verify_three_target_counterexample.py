"""Exact rational counterexample to extending the binary split theorem to three scalar targets."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
import json
from pathlib import Path

def moment_row(mu,C,alpha):
    @lru_cache(None)
    def m(a):
        if not any(a):return Q(1)
        i=next(i for i,v in enumerate(a) if v)
        b=list(a);b[i]-=1
        ans=mu[i]*m(tuple(b))
        for j,v in enumerate(b):
            if v:
                z=b.copy();z[j]-=1
                ans+=v*C[i][j]*m(tuple(z))
        return ans
    return m(tuple(alpha))

def normprod(M,C):
    # Product of three squared column norms, exactly expand over 2 independent rows.
    out=Q(0)
    for a in product((0,2),repeat=3):
        out+=moment_row(M[0],C,a)*moment_row(M[1],C,tuple(2-i for i in a))
    return out

x=(Q(1),Q(-1),Q(0))
w=(Q(1,2),Q(1,2),Q(-1))
# M=A L, L with rows x,w.  A0=diag(1,1/10), A1=I.
# S0=A0^T A0=diag(1,1/100) SPD, S1=I, S1-S0 PSD.
M0=(x,tuple(a/10 for a in w));M1=(x,w)
def direct(s,e):
    return (50-2*s+Q(13,8)*s*s+s**3/16
        +2*e*(29+Q(11,2)*s+Q(9,16)*s*s)
        +4*e*e*(8+Q(3,2)*s)+8*e**3)
rows=[]
for eps in (Q(0),Q(1,1000),Q(1,100),Q(1,20),Q(1,10)):
    C=tuple(tuple(Q(1)+eps*(i==j) for j in range(3)) for i in range(3))
    a,b=normprod(M0,C),normprod(M1,C)
    assert a==direct(Q(1,100),eps) and b==direct(Q(1),eps)
    rows.append(dict(eps=str(eps),F0=str(a),F1=str(b),difference=str(b-a),decimal=float(b-a)))
    if eps==Q(1,1000):assert b<a
# Boundary calculation from the rank-one circular Taylor expansion.
C=tuple(tuple(Q(1) for j in range(3)) for i in range(3))
a=normprod((x,(Q(0),)*3),C);b=normprod(M1,C)
assert b-a==Q(-5,16)
# Validate exact polynomial on additional rational matrix means and SPD correlations.
checks=0
for eps in (Q(0),Q(1,100),Q(1,6),Q(1,3),Q(2)):
    C=tuple(tuple(Q(1)+eps*(i==j) for j in range(3)) for i in range(3))
    for t in (Q(0),Q(1,100),Q(1,4),Q(1,2),Q(1),Q(2),Q(3)):
        assert normprod((x,tuple(t*a for a in w)),C)==direct(t*t,eps)
        checks+=1
ans=dict(polynomial_checks=checks,x=[str(v) for v in x],w=[str(v) for v in w],boundary_difference=str(b-a),interior_cases=rows)
Path(__file__).with_name("verify_three_target_counterexample.json").write_text(json.dumps(ans,indent=2)+"\n")
print(json.dumps(ans,indent=2))
