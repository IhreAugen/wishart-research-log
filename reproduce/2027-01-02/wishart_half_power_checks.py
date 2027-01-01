"""Independent algebra and high-precision checks of the half-power proof.
Run with Python 3, sympy and mpmath. No repository files or network required.
"""
import sympy as sp
import mpmath as mp


def symbolic():
    b, t, mu, r = sp.symbols("b t mu r", real=True)
    z = sp.Symbol("z", real=True)
    S = b**2+t**2
    h = mu*t/sp.sqrt(S)
    F = sp.Function("F")
    J = S**(r/2)*F(h)
    f1 = sp.diff(F(z),z).subs(z,h)
    f2 = sp.diff(F(z),z,2).subs(z,h)
    # Check the chain rule before imposing the Gaussian ODE.
    assert sp.simplify(sp.diff(J,b) - b*S**(r/2-1)*(r*F(h)-h*f1)) == 0
    lap = sp.diff(J,b,2)+sp.diff(J,t,2)
    # Collect coefficients at an arbitrary S>0 before using S=b**2+t**2.
    ss = sp.Symbol("ss",positive=True)
    error = lap - S**(r/2-1)*(r**2*F(h)-h*f1+mu**2*b**2/S*f2)
    reduced = sp.expand(error.subs(S,ss) * ss**(3-r/2))
    # All remaining S powers are rational, eliminate the common radius.
    assert sp.factor(sp.together(reduced.subs(ss,S))) == 0
    lam, k = sp.symbols("lambda k")
    raw = r*(r-1)+(1+mu**2*lam)*k-lam*k**2
    cert = (r-k)*(r+k-1)+(1-lam)*k**2+mu**2*lam*k
    assert sp.expand(raw-cert) == 0
    print("PASS exact chain rule (2 identities) and nonnegative decomposition")


def check():
    mp.mp.dps = 55
    h = mp.mpf("0.5")
    def moment(x,r):
        return 2**(r/2)*mp.gamma((r+1)/2)/mp.sqrt(mp.pi)*mp.hyp1f1(-r/2,h,-x*x/2)
    n = 0
    err = mp.mpf(0)
    for exponent in ["1", "1.00001", "1.4", "2", "3.7"]:
        r = mp.mpf(exponent)
        # Smoothed moment, evaluated independently by the density integral.
        for z in [mp.mpf(0),mp.mpf("1.25")]:
            direct = mp.quad(lambda x: x**r*(mp.npdf(x-z)+mp.npdf(x+z)),[0,1,mp.inf])
            assert mp.almosteq(direct,moment(z,r),rel_eps=mp.mpf("1e-40"))
        for m in ["0","0.7","-3","7"]:
            mu = mp.mpf(m)
            for b,t in [(1,0),(0,1),(-2,3),(3,1),(1,-2)]:
                b,t = mp.mpf(b),mp.mpf(t)
                S = b*b+t*t
                lam = b*b/S
                def J(x,y):
                    return (x*x+y*y)**(r/2)*moment(mu*y/mp.sqrt(x*x+y*y),r)
                val = J(b,t)
                jb = mp.diff(lambda x:J(x,t),b)
                jt = mp.diff(lambda y:J(b,y),t)
                lap = mp.diff(lambda x:J(x,t),b,2)+mp.diff(lambda y:J(b,y),t,2)
                reduced = S*(lap/val-(jb/val)**2)
                z = mu*t/mp.sqrt(S)
                k = mp.diff(lambda x:moment(x,r),z,2)/moment(z,r)
                cert = (r-k)*(r+k-1)+(1-lam)*k*k+mu*mu*lam*k
                err = max(err,abs(cert-reduced))
                assert min(k,r-k,t*jt,reduced) > -mp.mpf("1e-42")
                if t != 0:
                    assert reduced>0
                n += 1
    assert err<mp.mpf("1e-42")
    print("PASS 10 density integrals and",n,"derivative checks, max absolute discrepancy",mp.nstr(err,6))
    r = h
    def negJ(x,y):
        s = x*x+y*y
        return s**(r/2)*moment(3*y/mp.sqrt(s),r)
    v = (mp.diff(lambda x:negJ(x,1),0,2)+mp.diff(lambda y:negJ(0,y),1,2))/negJ(0,1)
    assert v < -mp.mpf("0.28")
    print("Negative control, p=1/4, b=0, t=1, mu=3:",mp.nstr(v,22))
    print("This tests only the local sufficient condition, not the full conditional expectation.")


if __name__ == "__main__":
    symbolic()
    check()
