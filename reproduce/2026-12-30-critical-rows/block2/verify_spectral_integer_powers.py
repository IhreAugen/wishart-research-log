"""Exact spectral derivative certificates for integer scalar powers.

The whole continuous eigenvalue/load/correlation domain is reduced to a polynomial
coefficient certificate (or Sturm univariate check), not finite fixture sampling.
"""
import sympy as S
from pathlib import Path
from functools import lru_cache
import json,math
from verify_arbitrary_scalar_threshold import moment

def certificate(N,h):
    t=S.symbols(f"t0:{N}");x=S.symbols(f"x0:{N}");w=sum(a*b for a,b in zip(x,t))
    @lru_cache(None)
    def dm(deg):
        return S.prod(S.rf(S.Rational(1,2),j) for j in deg)/S.rf(S.Rational(N,2),sum(deg))
    def E(F):return S.expand(sum(coef*dm(deg) for deg,coef in S.Poly(F,*t).terms()))
    M,M1,M2,M3=[m.subs("w",w) for m in moment(N,h)];u=x[0]*t[0]
    R=sum(S.prod(x[j] for j in range(1,N) if j!=i)*t[i] for i in range(1,N));Q=S.prod(x[1:])
    A=E(M+u*M1);B=E(M1+u*M2);C=E(M2+u*M3)
    D=E(R*(M+2*M1)+(Q*t[0]**2+u*R)*(M1+2*M2))
    F=S.expand(A*(D+4*Q*C)-4*Q*B**2)
    return F,x

def main():
    out=[]
    for N,hs in [(2,range(1,5)),(3,range(1,11)),(4,range(4,7))]:
        for h in hs:
            F,x=certificate(N,h)
            if N==2:
                ps=S.Poly(F,x[0]);bad=[]
                for (i,),coef in ps.terms():
                    p=S.Poly(coef,x[1])
                    if min(p.coeffs())<0:
                        roots=p.count_roots(0,S.oo)
                        bad.append(dict(x_power=i,poly=str(S.factor(coef)),positive_roots=int(roots),value_at_one=str(p.eval(1)),leading_positive=bool(p.LC()>0)))
                positive=all(b['positive_roots']==0 and b['leading_positive'] for b in bad)
                rec=dict(N=N,h=h,power_coefficients=len(ps.terms()),sturm_checks=bad,proved=positive)
                assert positive==(h<=3)
            else:
                # Symmetry in the other N-1 eigenvalues allows ordering them.
                # Nonnegative gap coordinates cover the whole domain.
                y=S.symbols(f"y0:{N-1}")
                G=S.Poly(F.subs({x[i]:sum(y[:i]) for i in range(1,N)},simultaneous=True),x[0],*y)
                neg=[(j,str(c)) for j,c in G.terms() if c<0]
                rec=dict(N=N,h=h,shifted_coefficients=len(G.terms()),negative_coefficients=len(neg),example_negatives=neg[:10],proved=not neg)
                if N==3:assert not neg
            out.append(rec)
            print(rec,flush=True)
            Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=='__main__':main()
