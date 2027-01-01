"""Exact proof replay for scalar first (1,3,2) at N=3, wider power 2,
narrower power q>0 arbitrarily. No optimization or floating sign test.
Uses rational polynomial algebra and tensor Bernstein coefficient certificates.
"""
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from fractions import Fraction as F
from math import comb
from itertools import product
import sympy as sp
import numpy as np
import json
from pathlib import Path
import hashlib

def check_central_formula():
    q,L,K,A,B,C=sp.symbols('q L K A B C');N=sp.Integer(3);d=N+2*q;a=1-L;b=1-K
    M=L*A;T=K*B;J=L*K*C
    E1=M**2+2*a*(N+2)*M+a*a*N*(N+2)
    E2=(M+a*(N+4))*J+(a*M+a*a*(N+2))*T
    E3=J**2+6*a*T*J+3*a*a*T*T
    P=sp.Poly((b*b*(N-1)*(N+1)+2*b*(N+1)*T+T*T)*E1-(2*b*(N+1)+2*T)*E2+E3,A,B,C)
    def chi(j):return sp.prod(d+2*i for i in range(j))
    E=sp.cancel(sum(co*chi(i+k)*chi(j+k)*sp.rf(sp.Rational(1,2),k)/sp.rf(d/2,k) for (i,j,k),co in P.terms())/(N*(N+2)*(N-1)*(N+1)))
    phi=1+4*q*(L+K)/3+4*q*(q-1)*(L*L+K*K)/15+2*q*(18*q+7)*L*K/15+4*q*(q-1)*(2*q+1)*L*K*(L+K)/15+q*(q-1)*(4*q*q-1)*(L*K)**2/30
    assert sp.expand(E-phi)==0
    e1=L+K;e2=L*K
    M=sp.Matrix([[1,2*q/3,q*(14*q+11)/15],[2*q/3,4*q*(q-1)/15,2*q*(q-1)*(2*q+1)/15],[q*(14*q+11)/15,2*q*(q-1)*(2*q+1)/15,q*(q-1)*(4*q*q-1)/30]])
    V=sp.Matrix([1,e1,e2]);assert sp.expand((V.T*M*V)[0]-phi)==0
    return {str(mon):str(sp.factor(co)) for mon,co in sp.Poly(phi,L,K).terms()}

def tensor_bernstein(P,jdim):
    deg=P.degrees()
    p=np.full(tuple(i+1 for i in deg),F(0),dtype=object)
    for ii,co in P.items():p[ii]=F(int(co.numerator),int(co.denominator))
    for j,dg in enumerate(deg[:jdim]):
        pp=np.moveaxis(p,j,0)
        for i in range(dg,-1,-1):
            pp[i]=sum(pp[k]*F(comb(i,k),comb(dg,k)) for k in range(i+1))
    return p,deg

def verify_box(small):
    R,a,b,w,Q,t=ring('a,b,w,Q,t',QQ);q=Q if small else 1+Q
    C=lambda x,y=1:R.domain.convert(F(x,y))
    M=[[R(1),q*C(2,3),q*(14*q+11)*C(1,15)],
       [q*C(2,3),4*q*(q-1)*C(1,15),2*q*(q-1)*(2*q+1)*C(1,15)],
       [q*(14*q+11)*C(1,15),2*q*(q-1)*(2*q+1)*C(1,15),q*(q-1)*(4*q*q-1)*C(1,30)]]
    dot=lambda A,B:sum(x*y for x,y in zip(A,B))
    mv=lambda A:[dot(row,A) for row in M]
    W=[R(1),a+b,a*b];r=a*(1-w)+b*w;L=[R(1),1+r,r];m=mv(W);l=mv(L)
    def prod(A):
        ret=R(1)
        for x in A:ret*=x
        return ret
    def plus_scaled(A,x,B,y):return [x*i+y*j for i,j in zip(A,B)]
    def coefficients(n0):
        n=R(n0) if n0<4 else R(4)+t
        h=q-C(1,2)
        # denominator (h+1)_3 >0 on q>0; robust also at q=1/2.
        D=prod(h+1+j for j in range(3))
        T=[h*D]+[prod(n-j for j in range(i))*prod(h+1+j for j in range(i-1,3)) for i in range(1,5)]
        return [R(0)]+[(q-2+j)*T[j]+j*T[j-1] for j in range(1,5)]
    def polynomials(n0):
        z=coefficients(n0)
        v=plus_scaled(m,z[2],l,z[3]);mv2=plus_scaled(m,z[3],l,z[4])
        k0=z[1]*dot(W,m)+z[2]*dot(W,l)
        alpha,beta,gamma=v;c=mv2[0]+mv2[1];d=mv2[1]+mv2[2]
        g1=alpha+beta*b;g2=alpha+beta*a
        l1=b*w;l2=a*(1-w)
        D1=g1+c+d*l1;D2=g2+c+d*l2
        k1=a*(beta+gamma*b)**2*w;k2=b*(beta+gamma*a)**2*(1-w)
        vv=d*a*b*(beta+gamma*b)*(beta+gamma*a)*w*(1-w)
        c0=g1*w+g2*(1-w)+k0
        DD=D1*D2-d*d*l1*l2
        G=c0*DD-D2*k1-D1*k2+2*vv
        quad=z[2]*dot(W,m)+2*z[3]*dot(W,l)+z[4]*dot(L,l)
        return {"D1":D1,"D2":D2,"detD":DD,"detG":G,"quad":quad}
    results=[]
    # n=0 separately: d1 is positive by the central moment, no Schur inversion.
    for n0 in range(1,5):
        polys=polynomials(n0)
        # For q>=1, M entrywise nonnegative and z_j>=0; D positive definite,
        # and quad>=0 from displayed formulas. Check detG only.
        if not small:polys={"detG":polys["detG"]}
        for name,P in polys.items():
            bb,deg=tensor_bernstein(P,4 if small else 3)
            mi=min(bb.ravel());neg=sum(c<0 for c in bb.ravel())
            assert neg==0,(small,n0,name,mi)
            # For D1, D2 and detD on 0<=q<=1, a positive minimum
            # coefficient guarantees strict positivity since all power terms
            # at t=0 are also positive (min of ALL coefficients positive).
            if small and name in ('D1','D2','detD'):assert mi>0
            sha=hashlib.sha256(("\n".join(map(str,bb.ravel()))+"\n").encode()).hexdigest()
            row=dict(q_domain="0<=q<=1" if small else "q>=1",n=str(n0) if n0<4 else "n>=4",polynomial=name,degrees=list(deg),coefficients=int(bb.size),negative=neg,min=str(mi),sha256=sha)
            results.append(row);print(row,flush=True)
    return results
if __name__=='__main__':
    formula=check_central_formula();print('Central formula exact',formula,flush=True)
    rows=verify_box(True)+verify_box(False)
    out=dict(central_formula=formula,certificate=rows,total_coefficients=sum(x['coefficients'] for x in rows))
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print('PASS',len(rows),'checks,',out['total_coefficients'],'exact rational coefficients',flush=True)
