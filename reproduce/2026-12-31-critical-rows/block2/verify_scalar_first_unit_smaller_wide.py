"""Replay exact Wick conditional polynomials and rational Poisson signs.
Only tests; proof in scalar_first_unit_smaller_wide.md.
"""
import sympy as S
from fractions import Fraction as F
from math import prod
from pathlib import Path
import random,json
from verify_scalar_first_obstructions import determinant,power,mul,conditional
z,s=S.symbols('z s')
def gamma(q,N,j):
    return S.rf(2*q,j)/S.prod(N-r for r in range(j))
def L(P,q,N):
    P=S.Poly(S.expand(P),z)
    return S.factor(sum(c*gamma(q,N,j[0]) for j,c in P.terms()))
def components(M,v,N,k,l,q):
    V=M[:k,:k];W=M[k:,k:];X=M[:k,k:];u=v[:k,:];b=v[k:,:]
    A=(u.T*V.inv()*u)[0]; T=X.T*V.inv()*X; delta=b-X.T*V.inv()*u
    F0=W+z*T; det=F0.det(); adj=F0.adjugate()
    P0=L(det,q,N)
    P1=L((1+z)*(b.T*adj*b)[0],q,N)
    Q0=L(z*(delta.T*adj*delta)[0],q,N)
    a,h=S.symbols('a h')
    d2=S.Poly((F0+a*b*b.T+h*delta*delta.T).det(),a,h).coeff_monomial(a*h)
    Q1=L(z*(1+z)*d2,q,N)
    c=P1/A-Q1/A**2;d=Q0/A-Q1/A**2
    return S.factor(A),S.factor(P0),S.factor(c),S.factor(d)
def exact_raw():
    out=[]
    for N,k,l,q in [(2,2,1,1),(2,2,1,2),(3,3,2,1),(3,3,2,2),(4,3,2,1),(4,4,3,1),(3,2,3,1),(3,2,3,2),(4,3,4,1)]:
        M=S.eye(k+l)
        for i in range(min(k,l)):
            M[i,k+i]=M[k+i,i]=S.Rational(i+1,3+i)
        v=S.Matrix([(-1)**i*S.Rational(i+1,2) for i in range(k+l)])
        C=[[F(M[i,j]) for j in range(k+l)] for i in range(k+l)]
        raw=conditional(mul(power(determinant(N,list(range(k))),q,N),determinant(N,list(range(k,k+l)))), C, [F(i) for i in v],N,True)
        A,P0,c,d=components(M,v,N,k,l,S.Integer(q))
        K=S.prod(N-i+2*j for i in range(k) for j in range(q))*S.prod(N-i for i in range(l))
        H=S.Poly(S.expand(K*(P0*(1+s*A)**q+c*((1+s*A)**(q+1)-(1+s*A)**q)-d*((1+s*A)**q-(1+s*A)**(q-1)))),s)
        expect=[H.nth(j)/S.prod(N+2*i for i in range(j)) for j in range(H.degree()+1)]
        assert [S.Rational(i) for i in raw[:len(expect)]]==expect, (N,k,l,q,raw,expect)
        assert all(i==0 for i in raw[len(expect):])
        out.append(dict(N=N,k=k,l=l,q=q,conditional=list(map(str,expect))))
        print("raw",N,k,l,q,flush=True)
    return out
def factor_check():
    q,n,j=S.symbols('q n j',positive=True)
    a=1/q+(q+1)*j/(q*(n+q));b=1/q+(q-1)*j/(q*(n+q+j-1))
    D=j*(j+n)*(q+1)**2/(j**2*(q+1)**2+j*(3*n*q+2*n+2*q*q-1)+(n+q)*(n+q-1))
    assert S.factor(1-q*(b-1+b*b*q/(a+(a-b)*q))-D)==0
    count=0
    for N in range(2,11):
        for l in range(1,N):
            for q in map(S.Rational,['1/20','1/3','1','5/3','7','30']):
                A=sum(S.binomial(l-1,i)*gamma(q,N,i) for i in range(l))
                B=sum(S.binomial(l-1,i)*gamma(q,N,i+1) for i in range(l))
                assert S.factor(B/A-2*q/(N-l+1))==0
                count+=1
    return count
def rational():
    rng=random.Random(731)
    out=[]
    # Arbitrary oblique SPD residuals via random integer Cholesky.
    for N,k,l in [(2,2,1),(3,3,2),(4,4,3),(5,3,3),(3,2,3),(4,3,4)]:
        for q in map(S.Rational,['1/15','1/2','3/2','7/3','9']):
            T=S.Matrix(k+l,k+l,lambda i,j:rng.randint(-3,3))
            M=T*T.T+S.eye(k+l)/10
            v=S.Matrix([rng.randint(-5,5) for i in range(k+l)])
            v[0]=1
            A,P0,c,d=components(M,v,N,k,l,q)
            n=S.Rational(N,2)
            vals=[]
            for j in [0,1,2,3,7,12,100]:
                a=1/q+(q+1)*j/(q*(n+q));b=1/q+(q-1)*j/(q*(n+q+j-1))
                f=S.factor(P0+a*c-b*d)
                assert f>0,(N,k,l,q,j,f)
                vals.append(str(f))
            out.append(dict(N=N,k=k,l=l,q=str(q),min_score=str(min(map(S.Rational,vals)))))
            print("frac",N,k,l,q,flush=True)
    return out
if __name__=='__main__':
    results=dict(factor_check=factor_check(),raw=exact_raw(),rational=rational())
    Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=2)+'\n')
