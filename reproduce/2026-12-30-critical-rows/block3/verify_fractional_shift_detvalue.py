"""Exact algebraic sign checks for the top-subset Bernstein inequality and
strict bounded-readout determinant-level counterexample; numerical cross-check
of the latter using independent GIG normal transform."""
import sympy as S
from fractions import Fraction as F
from pathlib import Path
import json,math
import mpmath as mp

def main():
    x,b,y=S.symbols("x b y")
    # Lower bound after q→1, 0≤x≤1, exp(-x)≤1/(1+x).
    P=(2*(1+x)-(2-x)*b)*(1+x-b*b*(1-x))-4*x*b*(1-b)*(2-x)*(1+x)
    P_expected=4*y*(1-y)*x**3+(-y**3+9*y*y-12*y+6)*x*x+(3*y**3-y*y+2*y)*x+2*y*y*(2-y)
    assert S.expand(P.subs(b,1-y)-P_expected)==0
    assert S.expand((-y**3+9*y*y-12*y+6)-(9*(y-S.Rational(2,3))**2+2-y**3))==0

    q=F(11,10);t=F(1,3);b=1-2*t;Z=(q*q-1)/(2*t);g=F(1,100)
    rho=F(9,10);eta=rho*rho;x=(q-1)*g;gamma=F(-1,5)
    # E_g[s b exp(-t Z s)]' = L exp(-x).
    L=b/q**3*(1-x*q)
    const=Z*gamma*gamma
    expcoef=2*(1-2*eta*t)*(q-1)*b/q+Z*(-gamma*gamma+4*rho*gamma*t-4*eta*t*t)*L
    assert const==F(63,5000) and expcoef==F(-281432,12478125)
    upper=const+expcoef*(1-x)
    assert upper==F(-41308731,4159375000)<0
    # Independent numerical integral over normal transform. Not a sign certificate
    # (the exact rational upper bound above is the certificate).
    mp.mp.dps=45
    def f(v):return mp.mpf(v.numerator)/v.denominator
    Zm=f(Z);rm=f(rho);em=f(eta);gm=f(gamma)
    def eval_cond(gv):
        def integrand(xv):
            d=mp.sqrt(xv*xv+4*gv);y=(xv+d)/2;s=y*y;W=2*y/d
            w=Zm*s;M=1-mp.exp(-w/3)/3;M1=mp.exp(-w/3)/9;M2=-mp.exp(-w/3)/27
            val=(2+gm*gm*w)*M+(4*em+4*rm*gm*w)*M1+4*em*w*M2
            return mp.exp(-xv*xv/2)/mp.sqrt(2*mp.pi)*W*val
        return mp.quad(integrand,[-mp.inf,-1,0,1,mp.inf])
    v0=f(g);eps=mp.mpf('1e-6')
    approx=(eval_cond(v0+eps)-eval_cond(v0-eps))/(2*eps)
    direct=f(const)+f(expcoef)*mp.exp(-f(x))
    assert abs(approx-direct)<mp.mpf('1e-11')
    out={"top_lower_polynomial":str(P_expected),"bounded_readout_negative":{"constant":str(const),"exp_coefficient":str(expcoef),"x":str(x),"exact_rational_upper_bound":str(upper),"quadrature_replay":str(approx),"analytic_value":str(direct)}}
    Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n");print(out)
if __name__=="__main__":main()
