"""Bounded exact search for failure of odd-width singleton+pair conditional monotonicity.
This is about the intermediate pair determinants, NOT about conditioning only on
the full determinant. Centered trace targets with integer scalar powers."""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
import json,random,math
from verify_even_width_detvalue import compositions,multinomial,phase_block,add,mul,scale,powp,gauss_moment

def parallel_poly(L,p):
    z=(0,0,0) # a=sqrt(R), b1,b2
    out={z:1}
    # a,b1,b2 independent only b1,b2 integrated; linear in a with prescribed loading.
    for j,n in enumerate(p):
        q={tuple(int(k==i) for k in range(3)): L[i][j] for i in range(3) if L[i][j]}
        if n:out=mul(out,powp(q,2*n,z))
    ans=defaultdict(F)
    for (i,j,k),v in out.items():
        if j%2 or k%2:continue
        assert i%2==0
        ans[i//2]+=v*gauss_moment(j)*gauss_moment(k)
    return {k:v for k,v in ans.items() if v}
def condition_poly(L,p):
    nt=len(p);out=defaultdict(F)
    for ks in product(*(range(n+1) for n in p)):
        q=tuple(n-k for n,k in zip(p,ks))
        weight=math.prod(math.comb(n,k) for n,k in zip(p,ks))
        P=parallel_poly(L,ks)
        Q=phase_block(L[1:],[[0]*nt,[0]*nt],q)
        for i,v in P.items():
            for j,w in Q.items():out[i,j]+=weight*v*w
    return {k:v for k,v in out.items() if v}
def derivative_R(poly,R,g):
    return sum(i*v*R**(i-1)*g**j for (i,j),v in poly.items() if i)
def main():
    rng=random.Random(301230);count=0;neg=0;best=None
    for nt,p,lim in [(3,(1,1,1),300),(4,(1,1,1,1),240),(3,(2,1,1),240),(3,(2,2,1),120)]:
        for z in range(lim):
            L=[[rng.randint(-3,3) for j in range(nt)] for i in range(3)]
            if any(all(L[i][j]==0 for i in range(3)) for j in range(nt)):continue
            if not any(L[0]):continue
            P=condition_poly(L,p);count+=1
            for g in [F(1,100),F(1,10),F(1,2),F(1),F(2),F(5),F(10),F(50)]:
                for R in [F(0),F(1,100),F(1,10),F(1),F(3)]:
                    D=derivative_R(P,R,g)
                    if D<0:
                        neg+=1
                        record={"L":L,"powers":p,"R":str(R),"g":str(g),"derivative":str(D),"polynomial":[[i,j,str(v)] for (i,j),v in sorted(P.items())]}
                        if best is None:best=record
                        break
                if best:break
            if best:break
        if best:break
    out={"test_count":count,"first_exact_negative":best,"negative_count_before_stop":neg,"warning":"bounded search; no universal conclusion from absence of failure"}
    Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n")
    print(out)
if __name__=="__main__":main()
