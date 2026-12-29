"""Exact rank-two reduction and power certificates, independent series moments.
Uses rational arithmetic throughout, with rational square-root correlations to
avoid symbolic radicals. Test fixtures include N=k=2,3 and fractional shapes."""
from fractions import Fraction as F
import itertools as it, math, random, json
from pathlib import Path
def rf(x,m):return math.prod(x+i for i in range(m))
def ff(x,m):return math.prod(x-i for i in range(m))
def ps(p):return (-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))
def det(A):return sum(ps(p)*math.prod(A[i][j] for i,j in enumerate(p)) for p in it.permutations(range(len(A))))
def add(A,B):return [[a+b for a,b in zip(x,y)] for x,y in zip(A,B)]
def scale(c,A):return [[c*x for x in r] for r in A]
def outer(a,b):return [[x*y for y in b] for x in a]
def poly_add(a,b):return [x+y for x,y in zip(a,b)]
def poly_mul(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def interpolate(nodes,vals):
    c=[F(0)]*len(nodes)
    for i,xi in enumerate(nodes):
        p=[F(1)]
        for j,xj in enumerate(nodes):
            if i!=j:p=poly_mul(p,[-xj/(xi-xj),1/(xi-xj)])
        c=[x+y*vals[i] for x,y in zip(c,p)]
    return c
def rank_polys(S,V0,eta,w):
    k=len(S); vals=[[] for _ in range(5)];nodes=list(map(F,range(k+1)))
    for z in nodes:
        M=add(S,scale(z,V0));P=det(M)
        A=det(add(M,outer(eta,eta)))-P
        C=det(add(M,outer(w,w)))-P
        v=[a+b for a,b in zip(eta,w)]
        E=(det(add(M,outer(v,v)))-P-A-C)/2
        W=det(add(add(M,outer(eta,eta)),outer(w,w)))-P-A-C
        for l,t in zip(vals,[P,A,C,E,W]):l.append(t)
    p,a,c,e,b=[interpolate(nodes,x) for x in vals]
    assert all(x>=0 for pol in (p,a,c,b) for x in pol)
    assert all(u*u<=v*w for u,v,w in zip(e,a,c))
    assert a[-1]==c[-1]==e[-1]==b[-1]==0 and b[-2]==0
    return p,a,c,e,b
def weights(N,k,alpha):return [F(ff(N-j,k-j))*ff(N+2*alpha,j) for j in range(k+1)]
def integer_moments(N,alpha,h,rho):
    # independent expansion F_alpha(s)=u^(z+alpha) v^(-alpha).
    z=F(N,2)
    def moment(A,B):
        return sum(F(math.comb(h,j))*rf(A,j)*rf(B,h-j)*rho**(h-j) for j in range(h+1))*2**h
    return (moment(z+alpha,-alpha),moment(z+alpha+1,-alpha),
            moment(z+alpha,1-alpha),moment(z+alpha+1,1-alpha))
def fractional_integer_alpha(N,m,h,rho):
    z=F(N,2);tau=1-rho
    gamma_ratio=lambda j:F(rf(z+h,j))/F(rf(z,j))
    X=sum(math.comb(m,j)*rho**(m-j)*tau**j*gamma_ratio(j) for j in range(m+1))
    U=sum(math.comb(m,j)*rho**(m-j)*tau**j*gamma_ratio(j+1) for j in range(m+1))
    V=sum(math.comb(m-1,j)*rho**(m-1-j)*tau**j*gamma_ratio(j+1) for j in range(m))
    W=sum(math.comb(m-1,j)*rho**(m-1-j)*tau**j*gamma_ratio(j+2) for j in range(m))
    return X,U,V,W
def sumformula(N,k,alpha,h,pols,rho,integer_h):
    tau=1-rho; a=weights(N,k,alpha);a0=a[0]
    if integer_h:
        X,U,V,W=integer_moments(N,alpha,h,rho); X0,U0,_,_=integer_moments(N,F(0),h,rho)
        Xm=integer_moments(N,alpha-1,h,rho)[0]
    else:
        X,U,V,W=fractional_integer_alpha(N,int(alpha),h,rho);X0=F(1);U0=1+h/F(N,2)
        Xm=X/rho-tau*V/rho
    assert X==rho*Xm+tau*V and U==rho*V+tau*W
    P,A,C,E,Wp=pols
    # direct coefficient moment difference; choose sqrt(rho*tau) rational
    sq=lambda x:F(math.isqrt(x.numerator),math.isqrt(x.denominator))
    root=sq(rho*tau);assert root*root==rho*tau
    out=sum(x*(v*X-a0*X0) for x,v in zip(P,a))
    out+=sum(Wp[j]*(a[j+1]*U-a0*U0) for j in range(k))
    for j in range(k):
        da=a[j+1]-a[j]
        aa=a[j]*X+rho*da*Xm-a0*X0
        bb=a[j]*U+tau*da*W-a0*U0
        cc=root*da*V
        assert aa>=0 and bb>=0 and aa*bb>=cc*cc,(N,k,alpha,h,rho,j,aa,bb,cc)
        out+=C[j]*aa+A[j]*bb-2*E[j]*cc
    assert out>0,(N,k,alpha,h,rho,out)
    return out
# independent truncated Taylor series of MGF in scalar moment variable t.
def series_mul(x,y,h):
    r=[F(0)]*(h+1)
    for i,a in enumerate(x):
        for j,b in enumerate(y[:h+1-i]):r[i+j]+=a*b
    return r
def series_det(A,h):
    k=len(A);out=[F(0)]*(h+1)
    for p in it.permutations(range(k)):
        a=[F(ps(p))]+[F(0)]*h
        for i,j in enumerate(p):a=series_mul(a,A[i][j],h)
        out=[x+y for x,y in zip(out,a)]
    return out
def series_moment(N,k,alpha,h,C,K):
    B=add(C,K); z=F(N,2);rho=C[k][k];a=weights(N,k,alpha)
    # scalar mgf: plus, not minus; conditional matrix update +2t/(1-2b*t)*cross outer.
    Cs=[[[C[i][j]]+[2**l*rho**(l-1)*C[i][k]*C[j][k] for l in range(1,h+1)] for j in range(k)] for i in range(k)]
    Bs=[[[B[i][j]]+[2**l*B[i][k]*B[j][k] for l in range(1,h+1)] for j in range(k)] for i in range(k)]
    Ks=[[[v-w for v,w in zip(Bs[i][j],Cs[i][j])] for j in range(k)] for i in range(k)]
    out=[F(0)]*(h+1)
    for mask in range(1<<k):
        M=[[Ks[i][j] if mask>>j&1 else Cs[i][j] for j in range(k)] for i in range(k)]
        dets=series_det(M,h)
        out=[x+a[mask.bit_count()]*y for x,y in zip(out,dets)]
    mgf=[integer_moments(N,alpha,j,rho)[0]/math.factorial(j) for j in range(h+1)]
    return math.factorial(h)*series_mul(mgf,out,h)[h]
def main():
    rng=random.Random(2912294);cases=[]
    for N,k in [(2,2),(3,3),(4,4),(4,2),(6,6),(7,6)]:
        S0=[[F(rng.randrange(-2,3)) for j in range(k)] for i in range(k)]
        S=add([[F(i==j) for j in range(k)] for i in range(k)],
              [[sum(x*y for x,y in zip(S0[i],S0[j])) for j in range(k)] for i in range(k)])
        Vrows=[[F(rng.randrange(-2,3)) for j in range(k)] for i in range(max(1,k-1))]
        V0=[[sum(row[i]*row[j] for row in Vrows) for j in range(k)] for i in range(k)]
        eta=[F(rng.randrange(-3,4)) for _ in range(k)]
        w=[F(rng.randrange(-3,4)) for _ in range(k)]
        pols=rank_polys(S,V0,eta,w)
        for R,T in [(F(3,5),F(4,5)),(F(5,13),F(12,13)),(F(12,13),F(5,13))]:
            rho=R*R;tau=T*T
            xi=[R*x+T*y for x,y in zip(eta,w)]
            C0=add(S,outer(xi,xi));B0=add(add(add(S,V0),outer(w,w)),outer(eta,eta))
            C=[list(C0[i])+[R*xi[i]] for i in range(k)]+[[R*x for x in xi]+[rho]]
            B=[list(B0[i])+[eta[i]] for i in range(k)]+[eta+[F(1)]]
            K=add(B,scale(-1,C))
            for h in [F(1,8),F(1,2),F(7,3),F(21,2),F(65)]:
                out=sumformula(N,k,F(1),h,pols,rho,False);cases.append((N,k,1,str(h),str(rho),str(out)))
            # Explicit integer alpha region N>=k+1 or m<=N/2-1.
            for m in [2,3,5]:
                if k<N or m<=F(N,2)-1:
                    for h in [F(2,7),F(11,4),F(33)]:
                        out=sumformula(N,k,F(m),h,pols,rho,False);cases.append((N,k,m,str(h),str(rho),str(out)))
            # general rational alpha region including fractional alpha <1
            for alpha in [F(1),F(5,4),F(3,2),F(1,2),F(1,7)]:
                if alpha>=1:
                    a0=weights(N,k,alpha)[0]
                    ok=all((1-a0/aj)*(2*N+2+N*(lam:=2*alpha/F(N-j)))>=lam*max(0,2*lam-N)
                           for j,aj in enumerate(weights(N,k,alpha)[:-1]))
                else:
                    ok=(N-k+1)*(N+2*alpha-2)>=4
                if not ok:continue
                for h in [1,3,6]:
                    out=sumformula(N,k,alpha,h,pols,rho,True)
                    if k<=4:
                        direct=series_moment(N,k,alpha,h,C,K)-series_moment(N,k,F(0),h,C,K)
                        assert direct==out,(N,k,alpha,h, direct,out)
                    cases.append((N,k,str(alpha),h,str(rho),str(out)))
    print('exact full matrix certificates / moment differences',len(cases),flush=True)
    Path('verify_scalar_powers.json').write_text(json.dumps(cases,indent=1))
if __name__=='__main__':main()
