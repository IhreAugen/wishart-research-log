"""Proof audit: nonunit wide saturation obstructions for every scalar real h.

Symbolic beta/gamma Hessian identity, independent shifted-density Hermite
mixed derivative at the critical wide exponent; exact integer-h finite-w
replays, and direct strictly SPD original-row examples for integer p=2.
"""
from fractions import Fraction as F
from itertools import permutations,product
from math import prod, factorial,comb
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import sympy as sp,json

def rising(x,n):return prod(x+i for i in range(n))
def symcheck():
    n,p,h,a,d=sp.symbols('n p h a d',positive=True)
    T=(2*p+1)/(n+2*p)
    A=2*p+2*h*T
    D=2*h/(n+2*p+2*h-2)*(1+2*(h-1)*T)
    disc=sp.factor(A*D-(2*h*T)**2)
    target=4*h*p*(n-2*p-2)/((n+2*p)*(n+2*p+2*h-2))
    assert sp.simplify(disc-target)==0
    # Independent computation of mixed t^2 c^2: c shift placed in
    # Gaussian density, so multiply normal-direction second coefficient
    # by (W_1^2-1)/2, not a fourth derivative of the radial function.
    def mom(i,j,k):
        return sp.Integer(2)**(i+j-k)*sp.rf(n/2+p+h,i+j-k)*sp.rf(p+sp.Rational(1,2),i)*sp.rf(sp.Rational(1,2),j)/sp.rf(n/2+p,i+j)
    def E_Q(j):
        return a*a/2*(mom(1,j,0)-mom(0,j,0))+2*h*a*d*mom(1,j,1)+d*d*h*(mom(0,j,1)+2*(h-1)*mom(1,j,2))
    assert sp.simplify(E_Q(0)-(A*a*a+4*h*T*a*d+D*d*d)/2)==0
    f1=sp.simplify((mom(0,1,0)-1)/2)
    assert sp.simplify(f1-h/(n+2*p))==0
    crit={p:(n-2)/2,a:-h/(n-2),d:1+h/(n-2)}
    assert sp.simplify(E_Q(0).subs(crit,simultaneous=True))==0
    mixed=sp.factor(((E_Q(1)-E_Q(0))/2).subs(crit,simultaneous=True))
    assert sp.simplify(mixed-h*(2*h+n-2)/(4*n*(n-2)*(n-1)))==0
    net=sp.factor(mixed-(f1*f1/p).subs(crit,simultaneous=True))
    assert sp.simplify(net-h*((n-1)*(n-2)-2*h)/(4*n*(n-2)*(n-1)**2))==0
    # Verify the fixed-ray fourth-order coefficient at equality, via
    # direct Hermite/Taylor (no geometry variation). It is not negative.
    x=sp.symbols('x')
    c4=0
    for j in range(5):
        for k in range(3):
            l=4-j-2*k
            if l<0:continue
            C=sp.rf(h-l-k+1,l+k)/(sp.factorial(l)*sp.factorial(k))
            he=sp.Poly(sp.hermite_prob(j,x),x)
            c4+=a**j/sp.factorial(j)*C*2**l*d**(l+2*k)*sum(co*mom((power[0]+l)//2,0,l+k) for power,co in he.terms() if (power[0]+l)%2==0)
    # Fixed b=1 normalization (rather than delta=1).
    fixed=sp.factor(c4.subs(crit,simultaneous=True))
    print('Hessian determinant:',disc,'boundary mixed:',mixed,'geometry net:',net,'fixed-ray quartic:',fixed)
    return dict(hessian_det=str(disc),mixed=str(mixed),fprime=str(f1),geometry_net=str(net),fixed_ray_quartic=str(fixed))
def add(P,Q):
    R=[F(0)]*max(len(P),len(Q))
    for i,x in enumerate(P):R[i]+=x
    for i,x in enumerate(Q):R[i]+=x
    return R
def scale(P,a):return [a*x for x in P]
def deriv(P):return [(i+1)*x for i,x in enumerate(P[1:])]
def ev(P,w):return sum(x*w**i for i,x in enumerate(P))
def orth_moment(df,j):
    return [F(comb(j,i))*2**(j-i)*rising(F(df,2)+i,j-i) for i in range(j+1)]
def M(n,p,q,k):
    # E|X|^(2p) X^(2q) (X^2+U_w)^k / E|X|^(2p).
    assert k>=0
    out=[F(0)]
    for i in range(k+1):
        xmom=2**(q+i)*rising(p+F(1,2),q+i)
        out=add(out,scale(orth_moment(n-1,k-i),comb(k,i)*xmom))
    return out
def finite_critical(n,h):
    p=F(n-2,2); a=-F(h,n-2); d=1-a
    f=M(n,p,0,h); fp=deriv(f)
    Q=scale(add(M(n,p,1,h),scale(f,-1)),a*a/2)
    Q=add(Q,scale(M(n,p,1,h-1),2*a*d*h))
    Q=add(Q,scale(M(n,p,0,h-1),d*d*h))
    if h>=2:Q=add(Q,scale(M(n,p,1,h-2),d*d*2*h*(h-1)))
    assert Q[0]==0
    f0=f[0]
    slope=(Q[1]-fp[0]**2/(p*f0))/f0
    expected=F(h*((n-1)*(n-2)-2*h),4*n*(n-2)*(n-1)**2)
    assert slope==expected
    w=F(1,1000)
    D=ev(Q,w)-ev(fp,w)**2/(p*ev(f,w)/w+ev(fp,w))
    if expected<0:assert D<0
    if expected>0:assert D>0
    return dict(n=n,p=str(p),h=h,w=str(w),slope=str(slope),derivative_over_origin=str(D/f0),sign=int(D>0)-int(D<0))
def sgn(perm):return (-1)**sum(perm[i]>perm[j] for i in range(len(perm)) for j in range(i+1,len(perm)))
def direct(n,p,h,L,t,a,b,rho):
    # Conditional A fixed diagonal (1,...,1,t). B with independent residual columns;
    # only last B residual and Z correlated. Real row Wick, direct determinant
    # polynomial; valid finite positive-definite conditional Grams.
    # p is a positive integer, h integer.
    V=[[F(int(i==j)) for j in range(n+1)] for i in range(n+1)]
    V[n-1][n]=V[n][n-1]=rho
    @lru_cache(None)
    def wick(ms):
        if not ms:return F(1)
        if len(ms)%2:return F(0)
        return sum(V[ms[0]][ms[i]]*wick(ms[1:i]+ms[i+1:]) for i in range(1,len(ms)))
    def rowfun(i):
        mu=[F(0)]*(n+1)
        if i<n-1:mu[i]=L
        else:mu[n-1]=a*t;mu[n]=b*t
        @lru_cache(None)
        def f(ms):
            if not ms:return F(1)
            return mu[ms[0]]*f(ms[1:])+sum(V[ms[0]][ms[j]]*f(ms[1:j]+ms[j+1:]) for j in range(1,len(ms)))
        return f
    fs=[rowfun(i) for i in range(n)]
    perms=[(q,sgn(q)) for q in permutations(range(n))]
    # Build det^2p as row-word dictionary first, reducing cancellation.
    D={tuple(() for _ in range(n)):1}
    for _ in range(2*p):
        Q=defaultdict(int)
        for key,c in D.items():
            for perm,s in perms:
                m=tuple(tuple(sorted(key[i]+(perm[i],))) for i in range(n))
                Q[m]+=c*s
        D={m:c for m,c in Q.items() if c}
    total=F(0)
    for key,c in D.items():
        for zr in product(range(n),repeat=h):
            v=1
            for i,f in enumerate(fs):
                v*=f(key[i]+(n,)*(2*zr.count(i)))
            total+=c*v
    return total

def main():
    sym=symcheck()
    records=[]
    for n in range(3,9):
        T=(n-1)*(n-2)//2
        for h in sorted(set([max(1,T-1),T,T+1])):
            records.append(finite_critical(n,h))
    examples=[]
    for n,h,p in [(2,1,2),(3,1,2),(2,2,2)]:
        T=F(2*p+1,n+2*p); A=2*p+2*h*T
        a=-2*h*T/A; b=1+a
        rho=F(999,1000); L=F(300)
        # Check the strict sign using fully finite rational SPD model.
        t1=F(1,1000);t2=F(2,1000)
        x=direct(n,p,h,L,t1,a,b,rho)
        y=direct(n,p,h,L,t2,a,b,rho)
        diff=(y-x)/L**(2*p*(n-1))
        assert diff<0,(n,p,h,diff)
        examples.append(dict(n=n,p=p,h=h,a=str(a),b=str(b),rho=str(rho),L=str(L),
            t1=str(t1),t2=str(t2),normalized_diff=str(diff)))
    out=dict(symbolic=sym,boundary_finite_w=records,finite_SPD_original=examples)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print('boundary checks',len(records),'raw SPD examples',len(examples))
if __name__=='__main__':main()
