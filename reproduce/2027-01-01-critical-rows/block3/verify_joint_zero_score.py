"""Exact Gaussian polynomial checks of marginal scaling-score cancellation.
Checks algebra at integer powers only; not a proof of fractional-power estimates.
"""
import sympy as S, json
from pathlib import Path
from functools import lru_cache
@lru_cache(None)
def normal_moment(n):
    return 0 if n%2 else (1 if n==0 else int(S.factorial2(n-1)))
def expectation(poly, variables):
    v=0
    for powers,c in S.Poly(poly,*variables).terms():
        m=1
        for k in powers:
            m*=normal_moment(k)
            if not m: break
        v+=c*m
    return S.factor(v)
def fixture(n,l,p,q,rho,sigma,s,b):
    g=S.Matrix(n,n,lambda i,j:S.Symbol(f'g{i}{j}'))
    w=S.Matrix(n,l,lambda i,j:S.Symbol(f'w{i}{j}'))
    variables=list(g)+list(w)
    z=S.Symbol('z')
    A=g.copy()
    for j in range(n): A[0,j]=z*g[0,j]+int(j==0)
    U=S.expand(A.det()**(2*p))
    M=U.subs(z,0)
    Ua=U.subs(z,s)
    C=rho*g[:,:l]+sigma*w
    C[0,l-1]+=b
    D=S.expand((C.T*C).det())
    F=S.expand(D**q)
    # Differentiate with respect to C's first row in direction gR.
    y=S.Symbol('y')
    C1=C.copy()
    for j in range(l): C1[0,j]+=y*rho*g[0,j]
    dirF=S.expand(S.diff((C1.T*C1).det()**q,y).subs(y,0))
    score=(n-sum(g[0,j]**2 for j in range(n)))*F+dirF
    lhs=expectation((-z*S.diff(U,z)).subs(z,s)*F,variables)
    rhs=expectation(Ua*score,variables)
    zero=expectation(M*score,variables)
    sub=expectation((Ua-M)*score,variables)
    assert lhs==rhs==sub and zero==0,(lhs,rhs,sub,zero)
    return dict(N=n,ell=l,p=p,q=q,rho=str(rho),sigma=str(sigma),inverse_amplitude=str(s),smaller_amplitude=str(b),lhs=str(lhs),rhs=str(rhs),leading_minor_score=str(zero),subtracted_score=str(sub))
cases=[]
for rho,sigma in [(S.Rational(3,5),S.Rational(4,5)),(S.Integer(1),S.Integer(0)),(S.Integer(0),S.Integer(1))]:
    for p,q in [(1,0),(1,1),(2,1)]:
        cases.append(fixture(2,1,p,q,rho,sigma,S.Rational(2,3),S.Rational(3,2)))
for rho,sigma in [(S.Integer(1),S.Integer(0)),(S.Rational(3,5),S.Rational(4,5))]:
    cases.append(fixture(3,2,1,1,rho,sigma,S.Rational(1,2),S.Rational(1,3)))
out=dict(scope='Exact Wick polynomial checks of the Gaussian marginal rescaling score, including singular residuals. Fractional-power analytic bounds not tested by this script.',checked=len(cases),cases=cases)
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(f'{len(cases)} exact score and leading-minor cancellation checks passed')
