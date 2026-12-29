"""Exact replay for genuinely split binary forms with non-axis aligned factors."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parents[1]/'block1'))
from verify_binary_split import dirder,absq,mean_gram,psd_add,sumdiff
from fractions import Fraction as Q
from itertools import product
from math import factorial
import random,json
from functools import lru_cache

def moment_row(mu,C,alpha):
    @lru_cache(None)
    def m(a):
        if not any(a):return Q(1)
        i=next(i for i,v in enumerate(a) if v)
        b=list(a);b[i]-=1
        ans=mu[i]*m(tuple(b))
        for j,v in enumerate(b):
            if v:
                z=b.copy();z[j]-=1;ans+=v*C[i][j]*m(tuple(z))
        return ans
    return m(tuple(alpha))

def poly(forms):
    P={(0,0):Q(1)}
    for a,b in forms:
        new={}
        for (i,j),v in P.items():
            new[i+1,j]=new.get((i+1,j),0)+v*a
            new[i,j+1]=new.get((i,j+1),0)+v*b
        P={k:v for k,v in new.items() if v}
    return P

def cert(forms,B,U):
    P=poly(forms);A=P;ans=Q(0);d=len(forms)
    b1=tuple(row[0] for row in B);b2=tuple(row[1] for row in B)
    for r in range(d+1):
        A1=A
        for s in range(d+1-r):
            if not A1:break
            ans+=Q(2**(r+s),factorial(r)*factorial(s))*absq(A1,U)
            A1=dirder(A1,b2)
        A=dirder(A,b1)
    return ans

def raw(forms,B,M):
    n=len(forms)
    L=tuple(tuple(sum(a*b for a,b in zip(v,col)) for col in zip(*B)) for v in forms)
    C=tuple(tuple(sum(a*b for a,b in zip(v,w)) for w in L) for v in L)
    mu=[tuple(sum(a*b for a,b in zip(v,m)) for v in forms) for m in M]
    return sum(moment_row(mu[0],C,p)*moment_row(mu[1],C,tuple(2-a for a in p)) for p in product((0,2),repeat=n))

rng=random.Random(2812262);q=lambda:Q(rng.randint(-4,4),rng.randint(1,3));matches=diffs=0
for i in range(30):
    forms=[(q(),q()) for _ in range(2+i%5)]
    forms=[v if any(v) else (Q(1),0) for v in forms]
    if i%4==0:forms[-1]=forms[0]
    B=tuple(tuple(q() for _ in range(2)) for _ in range(2))
    if i%7==0:B=((Q(1),Q(0)),(Q(-2),Q(0)))
    M=tuple(tuple(q() for _ in range(2)) for _ in range(2))
    if i%3==0:M=(M[0],(0,0))
    U=mean_gram(M)
    assert cert(forms,B,U)==raw(forms,B,M)
    matches+=1
    for order in range(1,4):
        ws=[(q(),q()) for _ in range(order)]
        assert sumdiff(lambda V:cert(forms,B,V),U,ws)>=0
        diffs+=1
ans=dict(exact_projected_target_matches=matches,mixed_psd_forward_differences=diffs)
print(ans)
Path(__file__).with_name('verify_general_binary_split.json').write_text(json.dumps(ans,indent=2)+'\n')
