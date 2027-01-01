"""Exact audits for the affine-product subharmonicity classification.

Uses rational principal minors and independent direct evaluations of
Gram determinants at t=0,+/-1 for each active direction. No numerical Hessian.
The classification proof is analytic; finite checks are safeguards.
"""
from itertools import combinations
from fractions import Fraction as F
from math import prod
from functools import reduce
from pathlib import Path
import random,json
import sympy as sp

def coef(m,k,p):
    return F(max(1,m-k+1)-2,2)/p
def condition(al):
    neg=[i for i,a in enumerate(al) if a<0]
    if not neg:return True
    if len(neg)!=1:return False
    a=al[neg[0]]
    others=[v for j,v in enumerate(al) if j!=neg[0]]
    if any(v<=0 for v in others):return False
    return a+F(1)/(1+sum(F(1)/v for v in others))>=0
def matrix_psd(al):
    M=sp.Matrix([[sp.Rational(1+(al[i] if i==j else 0)) for j in range(len(al))] for i in range(len(al))])
    return all(M.extract(I,I).det()>=0 for k in range(1,len(al)+1) for I in combinations(range(len(al)),k))
def extremizing_vector(al):
    neg=[i for i,a in enumerate(al) if a<0]; assert neg
    i=neg[0]; x=[F(0) for _ in al]; x[i]=1
    for j,a in enumerate(al):
        if j!=i and a<=0:
            x[j]=-1
            return x
    S=sum(1/a for j,a in enumerate(al) if j!=i)
    for j,a in enumerate(al):
        if j!=i:x[j]=-1/(a*(1+S))
    return x

def direct(E,a,m,p,M=None):
    # E is N*k; T(u)=E+u a^T, with u supported on first m rows.
    E=sp.Matrix(E); a=sp.Matrix(1,len(a),a)
    if M is None:M=sp.zeros(E.cols)
    else:M=sp.Matrix(M)
    G=E.T*E+M; d0=G.det()
    assert d0>0
    gs=[]; lap=F(0)
    for i in range(m):
        U=sp.zeros(E.rows,1);U[i]=1
        T1=E+U*a; T2=E-U*a
        plus=(T1.T*T1+M).det(); minus=(T2.T*T2+M).det()
        d1=F((plus-minus)/2); d2=F(plus+minus-2*d0)
        g=p*d1/F(d0); gs.append(g)
        lap+=p*(d2/F(d0)-(d1/F(d0))**2)
    return gs,lap

def actual_sharp(m,ks,ps):
    N=max([m]+ks); al=[coef(m,k,p) for k,p in zip(ks,ps)]
    x=extremizing_vector(al)
    q=sum(x)**2+sum(a*g*g for a,g in zip(al,x))
    assert q<0
    logs=[]; gs=[]
    for k,p,g in zip(ks,ps,x):
        # Other columns remove min(k-1,m-1) active coordinates
        # and, if needed, ambient inactive coords; e1 remains.
        E=sp.eye(N)[:,:k]
        load=[g/(2*p)]+[0]*(k-1)
        grad,lap=direct(E,load,m,p)
        assert grad==[g]+[0]*(m-1)
        assert lap==coef(m,k,p)*g*g
        gs.append(grad);logs.append(lap)
    deriv=sum(logs)+sum(sum(v[i] for v in gs)**2 for i in range(m))
    assert deriv==q<0
    return dict(m=m,widths=ks,powers=[str(p) for p in ps],
          alpha=[str(a) for a in al],gradients=list(map(str,x)),laplacian_over_value=str(q))
def main():
    rng=random.Random(20261231); exponents=list(map(F,['1/4','1/2','3/4','1','3/2','2','3','5']))
    ncheck=0; npositive=0; sharp=[]
    for _ in range(1500):
        m=rng.randint(1,6); ks=[rng.randint(1,7) for j in range(rng.randint(1,4))]
        ps=[rng.choice(exponents) for j in ks]
        al=[coef(m,k,p) for k,p in zip(ks,ps)]
        c=condition(al); assert c==matrix_psd(al)
        ncheck+=1;npositive+=c
        if not c and len(sharp)<24:sharp.append(actual_sharp(m,ks,ps))
    # Purposeful boundary and counterexample controls.
    for m,ks,ps in [(3,[4,1],[F(3,2),F(1)]),(3,[4,1],[F(5,4),F(1)]),
                     (4,[7,1,2],[F(2),F(1),F(1)]),(3,[3,2],[F(100),F(1)]),
                     (3,[3,4],[F(100),F(100)]),(1,[1],[F(1,4)])]:
        al=[coef(m,k,p) for k,p in zip(ks,ps)]
        c=condition(al);assert c==matrix_psd(al)
        if not c:sharp.append(actual_sharp(m,ks,ps))
        else:
            # Boundaries can have zero but not negative score.
            assert all(a>=0 for a in al) or al[0]+1/(1+sum(1/a for a in al[1:]))>=0
    # Random projected affine fixtures with full-rank Gram after PSD shift;
    # direct normalized Laplacian and per-factor lower bound.
    raw=[]
    for _ in range(48):
        m=rng.randint(1,4); N=rng.randint(m,5)
        ks=[rng.randint(1,N) for j in range(rng.randint(1,3))]
        ps=[rng.choice(exponents) for k in ks]
        al=[coef(m,k,p) for k,p in zip(ks,ps)]
        GS=[]; LS=[]
        for k,p in zip(ks,ps):
            E=sp.Matrix([[rng.randint(-2,2) for _ in range(k)] for i in range(N)])
            a=[rng.randint(-2,2) for _ in range(k)]
            shift=sp.Matrix([[rng.randint(-1,1) for _ in range(k)] for i in range(k)])
            M=shift.T*shift+sp.eye(k)
            g,L=direct(E,a,m,p,M)
            assert L>=coef(m,k,p)*sum(x*x for x in g)
            GS.append(g);LS.append(L)
        D=sum(LS)+sum(sum(g[i] for g in GS)**2 for i in range(m))
        low=sum(a*sum(x*x for x in g) for a,g in zip(al,GS))+sum(sum(g[i] for g in GS)**2 for i in range(m))
        assert D>=low
        if condition(al):assert D>=0
        raw.append(dict(m=m,N=N,widths=ks,powers=list(map(str,ps)),criterion=condition(al),laplacian_over_value=str(D),bound=str(low)))
    result=dict(matrix_replays=ncheck,positive_classified=npositive,negative_sharp_direct=sharp,raw_projection_replays=raw)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print(ncheck,npositive,len(sharp),len(raw))
if __name__=='__main__':main()
