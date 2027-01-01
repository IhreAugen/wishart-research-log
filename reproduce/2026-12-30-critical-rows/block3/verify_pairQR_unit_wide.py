"""Exact finite checks of the paired QR unit-wide lift. Grouped row-minor identity,
direct real Gaussian residual/Wick moments and independent conditional circle phase.
No floating-point computation."""
from fractions import Fraction as F
from itertools import combinations,permutations
from collections import defaultdict
from pathlib import Path
import json,math
import sympy as S
from verify_even_width_detvalue import add,mul,powp,scale,gauss,gauss_moment,var,gap_poly,rising

def determinant(mat,z):
    n=len(mat);out={}
    if n==0:return {z:1}
    for p in permutations(range(n)):
        q={z:(-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))}
        for i,j in enumerate(p):q=mul(q,mat[i][j])
        out=add(out,q)
    return out
def unitdet(mat,k,z):
    out={}
    for inds in combinations(range(len(mat)),k):
        q=determinant([mat[i] for i in inds],z)
        out=add(out,mul(q,q))
    return out
def grouped_symbolic(rest):
    """Symbolic polynomial identity grouping all active-row types."""
    k=len(rest[0]);A=S.Matrix(2,k,S.symbols(f'x:{2*k}'));R=S.Matrix(rest)
    B=A.col_join(R);total=sum(B[list(I),:].det()**2 for I in combinations(range(B.rows),k))
    zero=sum(R[list(I),:].det()**2 for I in combinations(range(R.rows),k))
    one=0
    for I in combinations(range(R.rows),k-1):
        for i in range(2):
            one+=A[i,:].col_join(R[list(I),:]).det()**2
    two=0
    for I in combinations(range(R.rows),k-2):
        if not I:P=S.eye(k);w=1
        else:
            M=R[list(I),:];G=M*M.T;w=G.det()
            if w==0:continue
            P=S.eye(k)-M.T*G.inv()*M
        two+=w*(A*P*A.T).det()
    assert S.expand(total-zero-one-two)==0
    return {"k":k,"rest_rows":R.rows,"polynomial_terms":len(S.Poly(S.expand(total),*list(A)).terms())}
def active_conditional_C(rest,L,scalar,rest_R,rho,h):
    """Polynomial of C from raw independent Gaussian residual expectation.
    B_i=C L+E_B; Z_i=C z+rho*E_B[:,0]+sqrt(1-rho^2)*E_Z."""
    k=len(L[0]);z=(0,)*(4+2*(k+1))
    sigma=F(4,5) if abs(rho)==F(3,5) else F(1)
    assert rho*rho+sigma*sigma==1
    mat=[]
    scalar_pol={z:rest_R}
    for i in range(2):
        row=[]
        for j in range(k):
            p=var(z,4+i*(k+1)+j)
            for a in range(2):p=add(p,scale(var(z,2*i+a),L[a][j]))
            row.append(p)
        mat.append(row)
        b=add(scale(var(z,4+i*(k+1)),rho),scale(var(z,4+i*(k+1)+k),sigma))
        for a in range(2):b=add(b,scale(var(z,2*i+a),scalar[a]))
        scalar_pol=add(scalar_pol,mul(b,b))
    mat += [[{z:v} if v else {} for v in row] for row in rest]
    raw=mul(unitdet(mat,k,z),powp(scalar_pol,h,z))
    out=defaultdict(F)
    for key,value in raw.items():
        q=math.prod(gauss_moment(x) for x in key[4:])
        out[key[:4]]+=value*q
    return {k:v for k,v in out.items() if v}
def circle_poly(pol):
    a,b,c,d=S.symbols("a b c d") # C row-major
    u,v,U,V=S.symbols("u v U V")
    f=sum(S.Rational(x.numerator,x.denominator)*math.prod(j**e for j,e in zip((a,b,c,d),k)) for k,x in pol.items())
    subst={a:(u+v+U+V)/2,b:S.I*(-u+v+U-V)/2,
           c:(u+v-U-V)/(2*S.I),d:(-u+v-U+V)/2}
    p=S.Poly(S.expand(f.subs(subst,simultaneous=True)),u,v,U,V)
    out=defaultdict(F)
    for (i,j,k,l),coef in p.terms():
        if i!=k or j!=l:continue
        assert S.im(coef)==0
        coef=F(int(S.numer(coef)),int(S.denom(coef)))
        for n,x in gap_poly(i,j).items():out[n]+=coef*x
    return {n:x for n,x in out.items() if x}
def raw_pair(pol,alpha):
    z=(0,)*4;det=add(mul(var(z,0),var(z,3)),scale(mul(var(z,1),var(z,2)),-1))
    w=powp(det,2*alpha,z)
    return F(gauss(mul(pol,w)),gauss(w))
def main():
    fixtures=[
        ([[1,0,2],[0,1,-1],[1,1,0]],[[1,-1,2],[2,1,0]],[1,-2],2,F(3,5),1),
        ([[1,0,0],[1,2,0]],[[0,1,1],[2,-1,0]],[-1,1],1,F(-3,5),2),
        ([[1,2],[2,-1],[0,1]],[[1,2],[-1,1]],[2,-1],3,F(3,5),2),
    ]
    out=[]
    for rest,L,z,c,rho,h in fixtures:
        identity=grouped_symbolic(rest)
        raw=active_conditional_C(rest,L,z,c,rho,h);p=circle_poly(raw)
        assert p and min(p.values())>0
        rows=[]
        for a in [0,1,2]:
            x=raw_pair(raw,a);y=sum(v*rising(1+2*a,n) for n,v in p.items())
            assert x==y,(identity,a,x,y)
            rows.append({"alpha":a,"exact_conditional_polynomial_and_raw_Wick":str(x)})
        out.append({"row_minor_identity":identity,"scalar_power":h,"conditional_polynomial":[[n,str(v)] for n,v in sorted(p.items())],"raw_matches":rows})
    Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n")
    print("exact symbolic minor identities",len(out),"; exact phase/raw Wick",sum(len(x["raw_matches"]) for x in out))
if __name__=="__main__":main()
