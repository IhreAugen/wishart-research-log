"""Exact angular-averaged unit-replicated SPD example at N=3 and N=4.
All auxiliary targets are distinct noisy copies of the same +/- mean positions."""
from fractions import Fraction as F
from search_auxiliary_counterexample import add,mul,power,evaluate,chi_mom
import json
def full(N,b,L2,ell,eps,s0,s1):
    z=(0,)*(N-1)
    # common R + shift N eps from independent residual E_j (each unit target)
    T={z:N*eps}
    for i in range(N-1):
        v=list(z);v[i]=1;T[tuple(v)]=1
    Tprod=add(T,{z:L2});sq=mul(Tprod,Tprod)
    P={z:1}
    for i in range(1,N-1):
        v=list(z);v[i]=1
        wk=add(sq,{tuple(v):-4*L2})
        P=mul(P,power(wk,b,z))
    # main angular average difference is polynomial in T'=Tcommon+N eps and X.
    X,W,TW,M0=evaluate(P,N)
    Tmean=X+W+N*eps
    # E T'(T'-X) = E Tcommon W + eps*N*(E X + 2 E W) + (N eps)^2
    TTW=TW+N*eps*(X+2*W)+(N*eps)**2
    aa=ell*(ell*ell+ell*(F(5,2)*Tmean-4*X)+F(3,2)*TTW)
    bb=ell**3/2+F(9,16)*ell**2*Tmean
    cc=ell**3/16
    return aa,bb,cc,(s1-s0)*aa+(s1*s1-s0*s0)*bb+(s1**3-s0**3)*cc
def main():
    out=[]
    for N,b,L2,ell in [(3,4,F(25,4),F(729,100)),(4,7,F(529,25),F(484,25))]:
        for eps in [F(0),F(1,1000),F(1,100)]:
            a,b2,c,d=full(N,b,L2,ell,eps,F(1,400),F(1,100))
            out.append(dict(N=N,b=b,L2=str(L2),ell=str(ell),eps=str(eps),normalized_coefficients=list(map(str,[a,b2,c])),normalized_difference=str(d),approx=float(d)))
            print(N,b,eps,float(d),flush=True)
    # N=3 independent 3-var common Gaussian polynomial check
    from verify_auxiliary_spd import mainmom
    v0,norm=mainmom(F(1,20),F(1,1000),True);v1,norm2=mainmom(F(1,10),F(1,1000),True)
    assert norm==norm2
    a=next(o for o in out if o["N"]==3 and o["eps"]=="1/1000")
    assert F(a["normalized_difference"])==(v1-v0)/norm
    with open('verify_auxiliary_general_spd.json','w') as f:json.dump(out,f,indent=2)
if __name__=="__main__":main()
