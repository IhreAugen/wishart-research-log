"""Exact algebra and rational fixtures for the top-term Haar spectral order."""
import sympy as S
import random,json
from pathlib import Path
q,e=S.symbols("q eta")
out=[]
for N in [2,3]:
    a0=S.Rational(N*N+2,N*(N+2))
    p=(N+2*e)*q*q+((N+2*e)*S.Rational((N-1)**2,N*N)+N*a0-4*e)*q+a0*S.Rational((N-1)**2,N)
    a=S.Poly(p.subs(e,0),q);b=S.Poly(p.subs(e,1),q)
    assert min(a.coeffs())>0
    assert min(b.coeffs())>0 or S.discriminant(b.as_expr(),q)<0 and b.LC()>0
    # Check that symbolic Haar averaging identities give correct trace/inverse contractions.
    ls=S.symbols(f"l0:{N}",positive=True)
    T=sum(ls);R=sum(1/x for x in ls);d=S.prod(ls)
    A=(T*R+2*N)/S.Integer(N*(N+2));B=((N+1)*T*R-2*N)/S.Integer(N*(N-1)*(N+2))
    assert S.simplify(A+(N-1)*B-T*R/N)==0
    for l in ls:
        assert S.simplify(l*S.diff(d*T*R,l)/d-((T+l)*(R-1/l)+1))==0
    # Exact derivatives for arbitrary load-normal components and a perpendicular z norm.
    u,z,zp,rho=S.symbols("u z zp rho",real=True)
    F=d*((N+2*rho*rho)*R/N+A*z*z+B*zp*zp+(N+(z*z+zp*zp)*T/N)*u*u+4*rho*u*z)
    D=[S.factor(l*S.diff(F,l)/d) for l in ls]
    rng=random.Random(3012+N)
    for _ in range(240):
        vals={l:S.Rational(rng.randint(1,40),rng.randint(1,40)) for l in ls}
        vals.update({u:S.Rational(rng.randint(-12,12),3),z:S.Rational(rng.randint(-12,12),3),zp:S.Rational(rng.randint(0,12),3),rho:S.Rational(rng.randint(-99,99),100)})
        assert all(pol.subs(vals)>0 for pol in D)
    out.append(dict(N=N,eta0=str(a.as_expr()),eta1=str(b.as_expr()),derivative_checks=240*N))
Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n")
print(out)
