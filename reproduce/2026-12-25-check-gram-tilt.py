"""Independent finite polynomial checks for Gram-size lifting.
The proof handles positive real narrow powers; this code checks integer fixtures
via both direct shifted row Wick and a separate Gram/Bartlett reduction.
"""
from itertools import combinations,permutations
from math import prod, comb
from functools import cache
import sympy as sp

def chi(d,k): return prod(d+2*i for i in range(k))
def nm(k): return prod(range(1,k,2)) if k%2==0 else 0

def direct(n,k,l,p,q,S,g):
    m=k+l;b=2*max(p,q)+1;w=[b**j for j in range(n*m)]
    def add(a,c):
        z=a.copy()
        for i,x in c.items(): z[i]=z.get(i,0)+x
        return {i:x for i,x in z.items() if x}
    def mul(a,c):
        z={}
        for j,x in a.items():
            for i,y in c.items(): z[j+i]=z.get(j+i,0)+x*y
        return {j:x for j,x in z.items() if x}
    def det(rows,cols):
        return {sum(w[m*r+c] for r,c in zip(rows,pi)):
            (-1)**sum(pi[i]>pi[j] for i in range(len(pi)) for j in range(i+1,len(pi))) for pi in permutations(cols)}
    def gp(cols,power):
        a={}
        for rows in combinations(range(n),len(cols)):
            d=det(rows,cols);a=add(a,mul(d,d))
        z={0:1}
        for _ in range(power):z=mul(z,a)
        return z
    poly=mul(gp(tuple(range(k)),p),gp(tuple(range(k,m)),q));rb=b**m
    @cache
    def row(code,shift):
        if not code:return (1,)
        v=code;cnt=[]
        for _ in range(m):cnt.append(v%b);v//=b
        i=next(j for j,c in enumerate(cnt) if c);cnt[i]-=1
        out=[0]*(sum(cnt)+2 if shift else 1)
        if shift and g[i]:
            for d,x in enumerate(row(code-w[i],True)): out[d+1]+=g[i]*x
        for j,c in enumerate(cnt):
            if c and S[i][j]:
                for d,x in enumerate(row(code-w[i]-w[j],shift)):out[d]+=c*S[i][j]*x
        while len(out)>1 and not out[-1]:out.pop()
        return tuple(out)
    out=[0]*(2*p+2*q+1)
    for code,a in poly.items():
        z=code%rb;code//=rb
        v=a
        for _ in range(n-1):v*=row(code%rb,False)[0];code//=rb
        if v:
            for d,x in enumerate(row(z,True)):out[d]+=v*x
    assert all(not out[i] for i in range(1,len(out),2))
    return out[::2],len(poly)

t=sp.symbols('t')
T,P=sp.symbols('T P')
@cache
def phi(n,l,q):
    """Noncentral narrow moment from independent entry moments with canonical diagonal mean."""
    a,b=sp.symbols('a b')
    means=[a,b][:l]
    vars=sp.symbols(f'y:{n*l}')
    Y=sp.Matrix(n,l,vars)
    for i in range(l):Y[i,i]+=means[i]
    gram=Y.T*Y
    poly=sp.Poly(sp.expand(gram.det()**q),*vars,*means)
    out=0
    for exps,c in poly.terms():
        p=prod(nm(d) for d in exps[:n*l])
        if not p:continue
        ex=exps[n*l:];assert not any(d%2 for d in ex)
        out+=c*p*prod(v**(d//2) for v,d in zip(means,ex))
    out=sp.expand(out)
    if l==1:return out.subs(a,T)
    f,rem,repl=sp.symmetrize(out,[a,b],formal=True)
    assert rem==0
    return f.subs({repl[0][0]:T,repl[1][0]:P})

def check(n,p,q,C,a,c,bvec):
    l=n-1;C=sp.Matrix(C);a=sp.Matrix(1,l,a);bvec=sp.Matrix(1,l,bvec)
    # V,G standard; B=VC+independent standard. All covariance entries integer.
    K=sp.eye(n+l)
    K[:l,n:]=C;K[n:,:l]=C.T;K[n:,n:]=sp.eye(l)+C.T*C
    assert K.det()==1
    g=tuple(a)+ (c,)+tuple(bvec)
    orig,terms=direct(n,n,l,p,q,K.tolist(),g)
    uvars=sp.symbols(f'u:{l}');u=sp.Matrix(1,l,uvars)
    if l==1:
        x=sp.symbols('x');S=sp.Matrix([[x]]);sv=(x,)
    else:
        x,y,z=sp.symbols('x y z');S=sp.Matrix([[x,y],[y,z]]);sv=(x,y,z)
    def moment_s(m,deg):
        if l==1:return chi(m,deg[0])
        A,B,C=deg
        if B%2:return 0
        # Bartlett S11=chi_m², S12=sqrt(S11)N, S22=N²+chi_{m-1}²
        return chi(m,A+B//2)*sum(comb(C,i)*nm(B+2*i)*chi(m-1,C-i) for i in range(C+1))
    def expect(expr,m):
        poly=sp.Poly(sp.expand(expr),*sv,*uvars,t)
        out=0
        for exps,coeff in poly.terms():
            z=moment_s(m,exps[:len(sv)])*prod(nm(v) for v in exps[len(sv):-1])
            if z:out+=coeff*z*t**exps[-1]
        return sp.Poly(out,t)
    W=S+(u+t*a).T*(u+t*a)
    M=C.T*S*C+(u*C+t*bvec).T*(u*C+t*bvec)
    tr=sp.trace(M);d=M.det() if l>1 else tr
    F=sp.expand(phi(n,l,q).subs({T:tr,P:d}))
    exp=sp.Poly(0,t)
    for j in range(p+1):
        integrand=sp.expand(W.det()**(p-j)*F)
        normal=prod(chi(n-1-i,j) for i in range(l))
        old=expect(S.det()**j*integrand,n-1)
        new=normal*expect(integrand,n-1+2*j)
        assert old==new,(n,p,q,j,old,new)
        coeff=comb(2*p,2*j)*nm(2*p-2*j)*c**(2*j)
        exp+=sp.Poly(coeff*t**(2*j),t)*new
    expected=[exp.nth(2*j) for j in range(p+q+1)]
    assert expected==orig,(n,p,q,expected,orig)
    print('match',n,p,q,'g',g,'C',C.tolist(),'Phi',phi(n,l,q),'direct monomials',terms,'coefficients',expected,flush=True)

check(2,4,3,[[2]],[1],-2,[-3])
check(2,3,2,[[-2]],[2],3,[1])
check(3,3,2,[[2,-1],[1,3]],[2,-1],3,[-2,1])
check(3,2,3,[[1,2],[-2,1]],[1,2],-1,[-1,3])
# Negative control: same row count / equal width, no removable independent column.
neg,_=direct(1,1,1,1,1,[[4,3],[3,4]],(1,-1));assert neg==[34,-4,1]
print('equal-width negative control:',neg)
print('PASS direct Wick and independent Gram-tilt lifts')
