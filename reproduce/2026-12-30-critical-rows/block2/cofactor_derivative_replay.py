"""Independent exact cofactor/radial Wick verification for simultaneous no-first-choice monotonicity."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import permutations
from functools import lru_cache
from pathlib import Path
import math,json

def add(P,Q):
    R=defaultdict(int,P)
    for k,v in Q.items():R[k]+=v
    return {k:v for k,v in R.items() if v}
def mul(P,Q):
    R=defaultdict(int)
    for a,v in P.items():
        for b,w in Q.items():R[tuple(i+j for i,j in zip(a,b))]+=v*w
    return {k:v for k,v in R.items() if v}
def powp(P,m):
    R={(0,)*len(next(iter(P))):1}
    for i in range(m):R=mul(R,P)
    return R
def cof(N,j,offset,total):
    d=N-1;rows=[i for i in range(N) if i!=j];out={}
    for p in permutations(range(d)):
        q=[0]*total
        for i,k in zip(rows,p):q[offset+i*d+k]=1
        out[tuple(q)]=(-1)**(j+sum(p[i]>p[k] for i in range(d) for k in range(i+1,d)))
    return out
def sum_p(polys):
    R={}
    for P in polys:R=add(R,P)
    return R
def norm(L):return sum_p([mul(z,z) for z in L])
def odd(n):return math.prod(range(1,n+1,2))
def wcoeff(a,b):
    return {j:math.comb(a,j)*math.comb(b,j)*math.factorial(j)*odd(a-j-1)*odd(b-j-1) for j in range(min(a,b)+1) if (a-j)%2==0 and (b-j)%2==0}
def wide(N,p,r,s2,c,L):
    d=N*(N-1)
    cofactors=[cof(N,j,0,d) for j in range(N)]
    A=norm(cofactors)
    Vp=powp(A,p);proj=mul(powp(A,p-1),mul(cofactors[-1],cofactors[-1]))
    @lru_cache(None)
    def norm_moment(n,mu):
        return sum(math.comb(n,j)*mu**(n-j)*(1-c*c)**(j//2)*odd(j-1) for j in range(0,n+1,2))
    means=[c*L if i==j else F(0) for i in range(N) for j in range(N-1)]
    def mean(P):return sum(v*math.prod(norm_moment(i,m) for i,m in zip(k,means)) for k,v in P.items())
    M=mean(Vp);Q=mean(proj)
    vb=1-r*r;vz=1-s2;asq=r*r/vb;bsq=s2/vz;csq=s2*(1+r)**2/(vb*vz);abc=-r*s2*(1+r)/(vb*vz)
    out=vb**p*vz*odd(2*p-1)*(bsq*M+(p*asq*(N+(2*p-2)*csq)+4*p*abc)*Q)
    return out,Q/M,len(Vp),len(proj)
def scalar(N,p,r,s2,c):
    d=N*(N-1)
    A=[cof(N,j,0,2*d) for j in range(N)]
    B=[cof(N,j,d,2*d) for j in range(N)]
    V_A,V_B=norm(A),norm(B);D=sum_p([mul(a,b) for a,b in zip(A,B)])
    @lru_cache(None)
    def pair(a,b):
        return sum(v*c**j for j,v in wcoeff(a,b).items())
    def mean(P):return sum(v*math.prod(pair(i,j) for i,j in zip(k[:d],k[d:])) for k,v in P.items())
    M=[]
    for j in range(p+1):
        J=mul(mul(powp(V_A,p-j),powp(V_B,p-j)),powp(D,2*j))
        M.append(mean(J))
    kap=(r+s2)/(1-s2)
    even=sum(v*kap**j*M[j//2] for j,v in wcoeff(2*p-2,2*p).items())
    mixed=sum(v*kap**j*M[(j+1)//2] for j,v in wcoeff(2*p-1,2*p-1).items())
    val=s2*(1-s2)**(2*p-1)/N*(2*p*(2*p-1)*even-4*p*p*mixed)
    return val,M
def main():
    out=[]
    for N,p,r,s,c,L in [(2,2,F(2,5),F(1,2),F(3,4),F(2)),(3,3,F(1,6),F(9,14),F(19,20),F(2))]:
        assert 1-r-2*s*s>0
        wd,ratio,n,m=wide(N,p,r,s*s,c,L);sd,M=scalar(N,p,r,s*s,c);assert wd<0 and sd<0
        if N==2:
            old=json.loads(Path(__file__).with_name('all_first_choices_exact.json').read_text())
            assert wd==F(old['wide_derivative']) and sd==F(old['scalar_derivative'])
        rec=dict(N=N,p=p,r=str(r),s=str(s),c=str(c),L=str(L),wide_derivative=str(wd),scalar_derivative=str(sd),wide_derivative_float=float(wd),scalar_derivative_float=float(sd),cofactor_direction_ratio=str(ratio),wide_terms=[n,m],cofactor_moments=list(map(str,M)))
        print({k:v for k,v in rec.items() if k!='cofactor_moments'},flush=True);out.append(rec)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
