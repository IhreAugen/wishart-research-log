"""Exact all-parameter positivity of critical top-subset Taylor-remainder tests.

For each stated integer remainder order, phi_m(y)=(-1)^(m+1)(exp(-a*y)-sum_{j=0}^m(-a*y)^j/j!).
The determinant condition reduces to a polynomial in q,b,x,z=exp(-x), after
clearing a positive denominator. Expand q-1 and the Bernstein basis of b,
then prove every Taylor coefficient in x of e^(2x) times each scalar
coefficient is nonnegative. The infinite tail follows by polynomial
coefficients in n-T and 2^(n-T)>=1+(n-T), not finite sampling.
"""
import sympy as S
from math import factorial,comb
from functools import lru_cache
from pathlib import Path
import json

g,Z,w,t,a,q,b,x,z,v,n,u=S.symbols("g Z w t a q b x z v n u")
@lru_cache(None)
def mu(j):
    if j==-1:return 1/g
    if j==0:return S.Integer(1)
    return S.expand((2*j-1)*mu(j-1)+g*g*mu(j-2))
def E(P,l=0):
    return S.expand(sum(c*Z**k[0]*mu(k[0]+l) for k,c in S.Poly(P,w).terms()))
@lru_cache(None)
def blocks(j):
    # Ordinary noncentral chi-square moment, 2 degrees of freedom.
    M=sum(2**(j-i)*factorial(j)*comb(j,i)*w**i/S.Integer(factorial(i)) for i in range(j+1))
    M1=S.diff(M,w);M2=S.diff(M1,w)
    A=S.cancel(S.diff(g*g*E(M),g)/g)
    B=S.cancel(S.diff(g*g*E(M1),g)/g)
    C=S.cancel(S.diff(g*g*E(M2),g)/g)
    G=M+2*M1;D=S.expand(S.diff(E(G)+g*g*E(G,-1),g))
    return [A,B,C,D]
def numerator_direct(m):
    t0=(1-b)/2
    ep=b*z/q
    expA=(2-x)*ep
    exponential=[expA,-t*expA,t*t*expA,b*ep*(1-x*q)]
    polynomial=[sum((-a)**j/S.Integer(factorial(j))*blocks(j)[i] for j in range(m+1)) for i in range(4)]
    A,B,C,D=[S.cancel((-1)**(m+1)*(e-p.subs({Z:(q*q-1)/(2*t),g:x/(q-1),a:t/b},simultaneous=True)).subs(t,t0)) for e,p in zip(exponential,polynomial)]
    P=S.cancel(A*D+4*x*(q+1)/(2*t0)*(A*C-B*B))
    num,den=S.fraction(P)
    den=S.Poly(den,b,q)
    assert all(k>0 for k in den.coeffs()) and den.terms()
    return num,den.as_expr()
def numerator(m):
    # Termwise substitution g=x/(q-1), Z=(q^2-1)/(2t), a=t/b.
    # A', B'/t, C'/t^2, D are multiplied by b^m*q; all resulting
    # exponents of t, q-1, q+1 and b are nonnegative.
    t0=(1-b)/2
    out=[]
    for kind,der in [(0,0),(1,1),(2,2),(3,0)]:
        exp=(2-x)*b**(m+1)*z if kind==0 else -(2-x)*b**(m+1)*z if kind==1 else (2-x)*b**(m+1)*z if kind==2 else b**(m+2)*z*(1-x*q)
        polynomial=0
        for j in range(m+1):
            for (p,l),coef in S.Poly(blocks(j)[kind],g,Z).terms():
                if coef==0:continue
                assert l>=p and j>=l+der,(m,kind,j,p,l,coef)
                polynomial+=(-1)**j*coef/S.Integer(factorial(j))*b**(m-j)*q*t0**(j-l-der)*x**p*(q-1)**(l-p)*(q+1)**l/S.Integer(2**l)
        out.append(S.expand((-1)**(m+1)*(exp-polynomial)))
    A,B,C,D=out
    # g*Z=x(q+1)/(2t); restored B and C multipliers give t.
    P=S.Poly(S.expand(A*D+2*x*(q+1)*t0*(A*C-B*B)),q,b,x,z)
    positive_scale,num=P.clear_denoms()
    assert positive_scale>0
    return num.as_expr(),positive_scale*b**(2*m)*q*q
def exact_certificate(m):
    num,den=numerator(m)
    P=S.Poly(S.expand(num.subs(q,1+v)),v)
    coefficients=[]
    for (i,),f in P.terms():
        p=S.Poly(f,b);d=p.degree()
        for j in range(d+1):
            c=S.expand(sum(p.nth(k)*S.Rational(comb(j,k),comb(d,k)) for k in range(j+1)))
            if c!=0:coefficients.append((i,j,c))
    records=[]
    for i,j,c in coefficients:
        terms=S.Poly(c,x,z).terms()
        assert max(k for (a,k),co in terms)<=2
        degree=max(a for (a,k),co in terms)
        A,B=[S.expand(sum(co*S.ff(n,a)*S.Rational(1,mult**a) for (a,k),co in terms if k==2-mult)) for mult in (2,1)]
        for threshold in range(degree+1,40):
            PA=S.Poly(A.subs(n,u+threshold),u)
            PB=S.Poly(2**threshold*(1+u)*A.subs(n,u+threshold)+B.subs(n,u+threshold),u)
            if all(k>=0 for k in PA.coeffs()+PB.coeffs()):break
        else:raise AssertionError(("tail",m,i,j,A,B))
        finite=[]
        for N in range(threshold):
            value=sum(co*S.Integer(factorial(N)//factorial(N-a))*(2-k)**(N-a)
                      for (a,k),co in terms if N>=a)
            # For rational coefficient case, // only applies to the exact integer falling factorial.
            assert value>=0,(m,i,j,N,value)
            finite.append(str(value))
        records.append({"gap_power":int(i),"bernstein_index":int(j),"Taylor_tail_threshold":threshold,
                        "finite_scaled_coefficients":finite,
                        "tail_A_coefficients":[str(t) for t in PA.all_coeffs()],
                        "tail_lower_coefficients":[str(t) for t in PB.all_coeffs()]})
    return {"remainder_order":m,"positive_denominator":str(den),"Bernstein_gap_coefficients":len(records),"max_tail_threshold":max(j["Taylor_tail_threshold"] for j in records),"records":records}
def main():
    # Independent direct rational simplification confirms the fast termwise
    # substitution at the first three orders; asserts within numerator cover
    # each monomial at every order.
    import sys
    if "--cross-check" in sys.argv:
        for m in (1,2,3):
            p,d=numerator(m);q0,d0=numerator_direct(m)
            assert S.expand(p*d0-q0*d)==0
    results=[]
    for m in range(1,9):
        out=exact_certificate(m);results.append(out)
        print(m,out["positive_denominator"],out["Bernstein_gap_coefficients"],out["max_tail_threshold"],flush=True)
        Path(__file__).with_suffix(".json").write_text(json.dumps(results,indent=2)+"\n")
if __name__=="__main__":main()
