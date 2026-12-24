"""Exact integer regressions for the central scale-gradient theorem.
Arbitrary real powers are proved analytically; these checks exercise covariance
differentiation, sign symmetry, Gram reduction, and a negative equal-width control.
"""
from functools import cache
from itertools import permutations, combinations
from fractions import Fraction as Q
from math import prod
import sympy as sp
import mpmath as mp

def gram_power(n,k,l,p,q):
    m=k+l; b=2*max(p,q)+1
    weights=[b**j for j in range(n*m)]
    def add(a,c):
        z=a.copy()
        for j,x in c.items(): z[j]=z.get(j,0)+x
        return {j:x for j,x in z.items() if x}
    def mul(a,c):
        z={}
        for j,x in a.items():
            for i,y in c.items(): z[j+i]=z.get(j+i,0)+x*y
        return {j:x for j,x in z.items() if x}
    def det(rows,cols):
        z={}
        for pi in permutations(cols):
            s=(-1)**sum(pi[i]>pi[j] for i in range(len(pi)) for j in range(i+1,len(pi)))
            e=sum(weights[m*r+c] for r,c in zip(rows,pi))
            z[e]=z.get(e,0)+s
        return z
    def gp(cols,power):
        z={}
        for rows in combinations(range(n),len(cols)):
            d=det(rows,cols);z=add(z,mul(d,d))
        out={0:1}
        for _ in range(power):out=mul(out,z)
        return out
    poly=mul(gp(tuple(range(k)),p),gp(tuple(range(k,m)),q))
    # Split base-b degree codes row by row. No carry (column exponent <=2*p or 2*q).
    rowbase=b**m
    terms=[]
    for j,x in poly.items():
        degrees=[]
        for _ in range(n):
            degrees.append(j%rowbase);j//=rowbase
        assert j==0
        terms.append((x,tuple(degrees)))
    def evaluate(S,g=None,first_shift=False):
        if g is None: g=(0,)*m
        w=weights[:m]
        @cache
        def row(code):
            # dual numbers (zeroth, derivative wrt central rank-one covariance)
            # first_shift alternative stores second mean-shift coefficient
            if code==0:return 1,0,0
            z=code;counts=[]
            for _ in range(m):counts.append(z%b);z//=b
            i=next(j for j,c in enumerate(counts) if c)
            counts[i]-=1
            v=d=t1=0
            if first_shift:
                a0,a1,a2=row(code-w[i])
                t1+=g[i]*a0
                d+=g[i]*a2
            for j,c in enumerate(counts):
                if not c:continue
                z0,z2,z1=row(code-w[i]-w[j])
                v+=c*S[i][j]*z0
                d+=c*S[i][j]*z2
                if first_shift:t1+=c*S[i][j]*z1
                else:d+=c*g[i]*g[j]*z0
            return v,d,t1
        # ordinary rows (if first_shift, contribute only zeroth coefficients)
        f0=fd=0
        for x,degrees in terms:
            vs=[row(z) for z in degrees]
            f0+=x*prod(v[0] for v in vs)
            if first_shift:fd+=x*vs[0][1]*prod(v[0] for v in vs[1:])
            else:fd+=x*sum(vs[j][1]*prod(vs[i][0] for i in range(n) if i!=j) for j in range(n))
        return f0,fd
    return evaluate,len(terms)

def canon(k,l,diagonal,rhos):
    m=k+l;S=[[diagonal*int(i==j) for j in range(m)] for i in range(m)]
    for j,z in enumerate(rhos):S[j][k+j]=S[k+j][j]=z
    return S

def run_fixture(n,k,l,p,q,diag,rhos,gs):
    ev,N=gram_power(n,k,l,p,q)
    S=canon(k,l,diag,rhos);f,_=ev(S)
    matched=list(range(len(rhos)))+list(range(k,k+len(rhos)))
    unpaired=[i for i in range(k+l) if i not in matched]
    r=len(rhos)
    red,_=gram_power(n,r,r,p,q)
    Sr=[[S[i][j] for j in matched] for i in matched]
    fr,_=red(Sr)
    C=Q(f,fr)
    # Independent added columns, Bartlett Gram product E χ²_{n-r-j}^{power}
    def chi_moment(d,h):return prod(d+2*i for i in range(h))
    C_expected=diag**((k-r)*p+(l-r)*q)*prod(chi_moment(n-r-j,p) for j in range(k-r))*prod(chi_moment(n-r-j,q) for j in range(l-r))
    assert C==C_expected
    # derivative by exact Wick with full covariance vs reduced + unpaired scaling
    for g in gs:
        f0,df=ev(S,g); gr=[g[i] for i in matched]
        _,dr=red(Sr,gr)
        extra=sum((p if i<k else q)*Q(g[i]**2,diag)*f for i in unpaired)
        assert f0==f and df==C*dr+extra and df>0
        # independently expand first-row mean shift through t²
        fs,coeff=ev(S,g,True)
        assert fs==f and n*coeff==df
        print((n,k,l,p,q),rhos,'g',g,'F',f,'D_g',df,'reduced contribution',str(C*dr),'unpaired',str(extra))
    # Gradient zero entries by independent flips, positive 2x2 blocks; dual-number full Wick.
    m=k+l
    basis=[[int(i==j) for j in range(m)] for i in range(m)]
    diagd=[ev(S,g)[1] for g in basis]
    off={}
    for i,j in combinations(range(m),2):
        g=[int(z==i or z==j) for z in range(m)]
        off[i,j]=Q(ev(S,g)[1]-diagd[i]-diagd[j],2)
    for (i,j),z in off.items():
        if not (i<r and j==k+i):assert z==0
    for i in range(r):
        j=k+i
        assert diagd[i]>0 and diagd[j]>0 and diagd[i]*diagd[j]-off[i,j]**2>0
    assert all(x>0 for x in diagd)
    print('gradient',diagd,{str(key):str(v) for key,v in off.items() if v},'monomials',N,'C',C)

run_fixture(3,3,2,2,3,8,(3,-5),[(2,-3,1,-1,2),(0,0,1,0,0),(1,-1,0,-2,1)])
run_fixture(2,2,1,2,2,8,(7,),[(1,2,-3),(0,1,0),(2,0,-1)])
# Equal-width minimum row, negative control: 1-row scalar pair with rho=.75, opposing loads.
ev,_=gram_power(1,1,1,1,1)
S=canon(1,1,4,(3,))
f,df=ev(S,(1,-1))
assert df<0
print('equal-width countercontrol F,D',f,df)

# Independent special-case Riccati barrier algebra, symbolic crossing substitution.
p,q,c,t,L=sp.symbols('p q c t L',positive=True)
B=p*q-(p+q)*t*L-t*(1-t)*L**2
Lp_cross=(t-c)*L/(t*(1-t))
cross=sp.diff(B,t)+sp.diff(B,L)*Lp_cross
target=(p+q)*(c-1)*L/(1-t)+(2*c-1)*L**2
assert sp.simplify(cross-target)==0

# Rank-one matrix+scalar H via independent positive NB recurrence versus 2F1.
mp.mp.dps=70
for n,pv,qv,tv in [(2,'0.13','3.7','0.97'),(2,'7.2','0.22','0.6'),(3,'1.2','2.3','0.8'),(5,'0.1','0.2','0.99')]:
    c=mp.mpf(n)/2;p=mp.mpf(pv);q=mp.mpf(qv);t=mp.mpf(tv)
    H=mp.hyp2f1(-p,-q,c,t)
    term=(1-t)**(c+p+q);total=term
    for j in range(1,30000):
        term*=t*(c+p+j-1)*(c+q+j-1)/((c+j-1)*j)
        total+=term
        # This is only a numerical check of the exact identity.
        if j>100 and abs(term)<mp.mpf('1e-65')*total:break
    assert abs(H-total)<mp.mpf('1e-60')*H
    L=p*q/c*mp.hyp2f1(1-p,1-q,c+1,t)/H
    B=p*q-(p+q)*t*L-t*(1-t)*L**2
    assert B>0
    print('H recurrence',n,pv,qv,tv,'terms',j,'relative error',mp.nstr(abs(H-total)/H,4),'gradient determinant',mp.nstr(B,10))
print('PASS all exact fixtures and numerical recurrence diagnostics')
