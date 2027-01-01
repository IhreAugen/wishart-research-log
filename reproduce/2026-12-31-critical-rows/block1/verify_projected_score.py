"""Exact recurrence and algebra audit for generalized saturated obstruction."""
from fractions import Fraction as F
from math import comb,prod
from functools import lru_cache
from pathlib import Path
import sys
sys.set_int_max_str_digits(100000)
import hashlib,json,random
import sympy as sp

@lru_cache(None)
def M(d,h,w):
    if h==0:return F(1)
    a,b=F(1),d+w
    for j in range(1,h):
        a,b=b,(d+w+4*j)*b-2*j*(d+2*j-2)*a
    return b

def direct(d,h,w):
    return sum(F(comb(h,i))*2**(h-i)*prod(d/2+i+j for j in range(h-i))*w**i for i in range(h+1))

def evaluate(n,p,h,w):
    d=n+2*p; m=M(d,h,w); plus=M(d+2,h,w); minus=M(d-2,h,w)
    mp=h*M(d+2,h-1,w); s=mp/m; x=w*s
    assert 0<x<h
    assert plus==m+2*mp
    assert minus*(d-2+2*h)==(d-2)*m+2*w*mp
    # Direct weighted Gaussian row expansion in a,delta via normal density shift.
    A=((2*p+1)*plus-m)/2
    B=2*h*(2*p+1)*M(d+2,h-1,w)
    C=h*M(d,h-1,w)
    if h>=2:C+=2*h*(h-1)*(2*p+1)*M(d+2,h-2,w)
    assert 2*A-B==2*p*m
    assert A-B+C==p*minus
    # Independent quadratic minimizations in actual row direction a and volume direction ell.
    q=A-p*m*m/minus
    ell=-mp/(p*m/w+mp)
    a=1-m/minus
    net=q-mp*mp/(p*m/w+mp)
    raw=A+2*p*m*(a-1)+p*minus*(a-1)**2 + p*m*ell**2/w+mp*(ell**2+2*ell)
    assert net==raw
    score=s*(2*p+1+2*x)*(d-2+2*x)-2*(h-x)*(p+x)
    assert net/m==p*score/((p+x)*(d-2+2*x))
    return net/m,score,a,ell

def symbolic():
    x,p,h,l,d,u,k=sp.symbols('x p h l d u k')
    g=x*(x+p+sp.Rational(1,2))*(d-2+2*x)/((h-x)*(p+x))
    P=sp.factor((sp.diff(g,x)*(h-x)-4*(p+x+sp.Rational(1,2)))*2*(h-x)*(p+x)**2)
    co=sp.Poly(sp.cancel(P.subs(d,4*p+2+l)),x)
    expected=[h*l*p*(2*p+1),4*p*(h*l-h+2*p*p+p),2*h*l-2*h+l+20*p*p+10*p,4*(4*p+1),4]
    assert list(reversed(co.all_coeffs()))==[sp.expand(c) for c in expected]
    # Asymptotic polynomial coefficient of k at u=k-(d-1)/2+(d-1)(d-3)/(8*k).
    S=u*(u+2*p+1)*(u+d-2)-k*k*(u+2*p)
    U=k-(d-1)/2+(d-1)*(d-3)/(8*k)
    Laurent=sp.expand(S.subs(u,U))
    assert all(sp.simplify(Laurent.coeff(k,j))==0 for j in [3,2])
    assert sp.factor(Laurent.coeff(k,1))==(d-4*p-3)/2 or sp.simplify(Laurent.coeff(k,1)-(d-4*p-3)/2)==0
    return dict(barrier_coefficients=[str(c) for c in expected],high_h_large_k_coefficient=str(sp.factor(Laurent.coeff(k,1))))

def main():
    r=random.Random(2031); raw=[]
    # Direct finite binomial and recurrence both exact, plus independent quadratic score.
    for _ in range(72):
        n=r.randint(2,8); p=F(r.randint(1,15),r.randint(1,7)); h=r.randint(1,12); w=F(r.randint(1,10),r.randint(1,11))
        d=n+2*p
        for t in (d-2,d,d+2):assert M(t,h,w)==direct(t,h,w)
        val,score,a,ell=evaluate(n,p,h,w)
        lam=n-2*p-2
        if lam>=1 or (lam>=0 and h*(1-lam)<=p*(2*p+1)):assert val>=0
        raw.append([n,str(p),h,str(w),str(val)])
    fixtures=[(3,F(1,10),50,F(4,25)),(3,F(1,4),20,F(9,40)),(3,F(2,5),5,F(2,5)),(3,F(1,2),5,F(2,5)),
              (4,F(3,4),50,F(1,4)),(5,F(11,10),500,F(1,10)),(5,F(5,4),100,F(9,50)),
              (5,F(7,5),50,F(1,4)),(6,F(7,4),200,F(4,25)),(7,F(9,4),200,F(81,400))]
    negative=[]
    for n,p,h,w in fixtures:
        val,score,a,ell=evaluate(n,p,h,w)
        assert val<0
        txt=str(val)
        negative.append(dict(n=n,p=str(p),h=h,w=str(w),negative_normalized_derivative=float(val),
             exact_value_sha256=hashlib.sha256(txt.encode()).hexdigest(),numerator_bits=val.numerator.bit_length(),
             denominator_bits=val.denominator.bit_length(),optimal_a=float(a),optimal_ell=float(ell)))
    result=dict(symbolic=symbolic(),random_exact=raw,negative_replay=negative)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print('72 exact recurrences and quadratic reductions; 10 exact negative fixtures')
    for x in negative:print(x['n'],x['p'],x['h'],x['w'],x['negative_normalized_derivative'])
if __name__=='__main__':main()
