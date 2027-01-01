"""Exact determinant-value monotonicity certificate at N=r=k=2, integer h.
Polynomial coefficient signs over all positive determinant and loading scales.
"""
import sympy as S,math,json
from pathlib import Path
from functools import lru_cache
from verify_arbitrary_scalar_threshold import moment
g,Z,w=S.symbols("g Z w")
@lru_cache(None)
def mu(j):
    if j==-1:return 1/g
    if j==0:return S.Integer(1)
    return S.expand((2*j-1)*mu(j-1)+g*g*mu(j-2))

def E(p,l=0):
    return S.expand(sum(c*Z**j[0]*mu(j[0]+l) for j,c in S.Poly(p,w).terms()))
def main():
    out=[]
    for h in range(1,17):
        M,M1,M2,_=moment(2,h)
        A=S.diff(g*g*E(M),g);B=S.diff(g*g*E(M1),g);C=S.diff(g*g*E(M2),g)
        G=M+2*M1;D=S.diff(E(G)+g*g*E(G,-1),g)
        # All h>=1 certificates rely on D0>0 and eta-affinity; eta=1 is the only nontrivial endpoint.
        P=S.Poly(S.expand(A*(D+4*Z*C)-4*Z*B**2),g,Z)
        assert min(P.coeffs())>0,(h,[(r,c) for r,c in P.terms() if c<0][:3])
        out.append(dict(h=h,nonzero_coefficients=len(P.terms()),minimum_coefficient=str(min(P.coeffs()))))
        print(out[-1],flush=True)
        Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n")
if __name__=="__main__":main()
