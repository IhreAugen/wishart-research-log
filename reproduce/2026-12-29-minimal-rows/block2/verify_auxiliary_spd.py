"""Exact positive definite conditional counterexample for N=3,
two auxiliary targets of power 4 and their independent unit-power replication."""
from fractions import Fraction as F
from collections import defaultdict
import math,json
def add(a,b):
    c=a.copy()
    for k,v in b.items():c[k]=c.get(k,0)+v
    return {k:x for k,x in c.items() if x}
def mul(a,b):
    c=defaultdict(int)
    for k,v in a.items():
        for l,w in b.items():c[tuple(i+j for i,j in zip(k,l))]+=v*w
    return {k:x for k,x in c.items() if x}
def scale(x,a):return {k:x*v for k,v in a.items() if x*v}
def norm(mu):
    n=len(mu);zero=(0,)*n
    a={zero:sum(x*x for x in mu)}
    for j,m in enumerate(mu):
        v=list(zero);v[j]=1;unit=tuple(v)
        a[unit]=2*m;v[j]=2;a[tuple(v)]=1
    return {k:x for k,x in a.items() if x}
def rising(a,n):return math.prod(a+j for j in range(n))
def mom_poly(mu,p,eps,duplicate=False):
    n=len(mu);zero=(0,)*n;base=norm(mu)
    if duplicate:
        base=add(base,{zero:n*eps})
        A={zero:F(1)}
        for j in range(p):A=mul(A,base)
        return A
    out={};A={zero:F(1)}
    for j in range(p+1):
        c=math.comb(p,j)*rising(F(n,2)+j,p-j)*(2*eps)**(p-j)
        out=add(out,scale(c,A));A=mul(A,base)
    return out
def E(P):
    return sum(c*math.prod(math.prod(range(1,j,2)) for j in k) for k,c in P.items() if all(j%2==0 for j in k))
def mainmom(t,eps,duplicate):
    # ell=(27/10)^2, L=(5/2). The only varying mean row is row 2,
    # so S0=diag(1,(1/20)^2,1) <= S1=diag(1,(1/10)^2,1).
    r=F(27,10);L=F(5,2)
    means=[(r,r*t/2,0),(-r,r*t/2,0),(0,-r*t,0),(0,0,L),(0,0,-L)]
    aux=mul(mom_poly(means[3],4,eps,duplicate),mom_poly(means[4],4,eps,duplicate))
    P=aux
    for mu in means[:3]:P=mul(P,mom_poly(mu,1,eps,False))
    return E(P),E(aux)
def main():
    out=[]
    for dup in [False,True]:
        for eps in [F(0),F(1,10000),F(1,1000),F(1,100),F(1,20)]:
            f0,w0=mainmom(F(1,20),eps,dup);f1,w1=mainmom(F(1,10),eps,dup);assert w0==w1
            d=(f1-f0)/w0
            out.append(dict(copies_unit=dup,eps=str(eps),normalized_difference=str(d),raw_difference=str(f1-f0),approx=float(d)))
            print(dup,eps,float(d),str(d)[:150])
    assert any(x["copies_unit"] and x["eps"]=="1/1000" and x["approx"]<0 for x in out)
    with open("verify_auxiliary_spd.json","w") as f:json.dump(out,f,indent=2)
if __name__=="__main__":main()
