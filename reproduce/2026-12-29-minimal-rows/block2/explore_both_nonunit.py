"""Exact targeted equal-width N=2 scalar-loading family, both wide integer powers >=2.
Probes fixed wide-first ordering at all scalar powers via polynomial Sturm.
Not a proof outside the frozen covariance family."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
import itertools as it,json
import sympy as sp
h=sp.symbols('h')
def mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return c
def add(a,b):
    return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def gamma_poly(k):
    c=[F(1)]
    for j in range(k):c=mul(c,[2*(j+1),2])
    return c
def coefficients(a,b,s):
    @lru_cache(None)
    def W(i,j):
        if (i+j)%2:return F(0)
        if i==j==0:return F(1)
        if i:return (i-1)*W(i-2,j)+(j*s*W(i-1,j-1) if j else 0) if i>1 else (j*s*W(0,j-1) if j else 0)
        return (j-1)*W(0,j-2)
    result={}
    for l in range(2*a+1):
        for r in range(2*b+1):
            if (l+r)%2:continue
            m,n=2*a-l,2*b-r
            val=F(0)
            for i in range(m+1):
                for j in range(n+1):
                    val+=(-1)**(i+j)*comb(m,i)*comb(n,j)*W(m-i,n-j)*W(2*a-i,2*b-j)*W(i,j)**2
            result[l,r]=comb(2*a,l)*comb(2*b,r)*val
    return result
def expand_conditional(C,a,b,x,y):
    # Powers of R after means lambda_A sqrt(R) & lambda_B sqrt(R)
    out=[F(0)]*(a+b+1)
    for (i,j),v in C.items():out[(i+j)//2]+=v*x**i*y**j
    return out
def gamma_eval_poly(c):
    out=[F(0)]
    for j,x in enumerate(c):out=add(out,[x*v for v in gamma_poly(j)])
    return out
def differences(a,b,s,x,y,fcoef,acoef,bcoef):
    Fboth=gamma_eval_poly(expand_conditional(fcoef,a,b,x,y))
    FA=gamma_eval_poly(expand_conditional(acoef,a,0,x,F(0)))
    FB=gamma_eval_poly(expand_conditional(bcoef,0,b,F(0),y))
    DA=add(Fboth,[-FA[0]*v for v in FB])
    DB=add(Fboth,[-FB[0]*v for v in FA])
    DS=Fboth.copy();DS[0]=F(0)  # subtract baseline E(D_A^a D_B^b)
    return DA,DB,DS
def evalp(p,x):return sum(v*x**i for i,v in enumerate(p))
def positive_test(p):
    while len(p)>1 and p[-1]==0:p=p[:-1]
    if p[0]<0:return False,None
    if min(p)>=0:return True,'positive coefficients'
    P=sp.Poly.from_list([sp.Rational(v.numerator,v.denominator) for v in p[::-1]],h,domain=sp.QQ)
    if P.LC()<=0:return False,'negative leading'
    # exact square-free root count on (0,+infty); any odd root means negative interval,
    # starting at p(0)>0 and positive leading.
    sign0=next((v for v in p if v),0)
    if sign0<0:return False,'negative near zero'
    fac=sp.factor_list(P)[1]
    odd=sum(f.count_roots(0,sp.oo) for f,k in fac if k%2 and f.eval(0)!=0)
    return (odd==0, 'Sturm' if odd==0 else "odd positive root")
def main():
    grids=[]
    for a,b in [(2,2),(2,3),(3,3),(2,4),(4,4),(3,4)]:
        for s in [F(0),F(1,2),F(4,5),F(99,100),F(999,1000)]:
            fc=coefficients(a,b,s);ac=coefficients(a,0,s);bc=coefficients(0,b,s)
            for t in [F(1,100),F(1,10),F(1,2),F(1),F(2),F(4)]:
                for ratio in [F(-1),F(-a,b),F(-1,4),F(1)]:
                    x=t;y=t*ratio
                    DA,DB,DS=differences(a,b,s,x,y,fc,ac,bc)
                    pa,ta=positive_test(DA);pb,tb=positive_test(DB)
                    rec=(a,b,s,x,y,pa,pb,ta,tb,DA,DB,DS)
                    grids.append(rec)
                    if not pa or not pb:
                        print("wide-first polynomial violation",rec,flush=True)
                        # find simple rational h with negative sign if possible.
                        for q in [F(1,100),F(1,10),F(1,2),F(1),F(2),F(4),F(10),F(30),F(100),F(1000)]:
                            if min(evalp(DA,q),evalp(DB,q))<0:
                                print("explicit sign",q,evalp(DA,q),evalp(DB,q),evalp(DS,q),flush=True);break
    print("fixtures",len(grids),"wide-negative",sum(not u[5] or not u[6] for u in grids),"non-coefficient",sum(u[7]=='Sturm' or u[8]=='Sturm' for u in grids))
    bad=[u for u in grids if not u[5] or not u[6]]
    with open("explore_both_nonunit.json","w") as f:
        json.dump(dict(fixtures=len(grids),bad_count=len(bad),
                       first_bad=str(bad[0]) if bad else None,
                       sturm_count=sum(u[7]=='Sturm' or u[8]=='Sturm' for u in grids)),f,indent=1)
if __name__=='__main__':main()
