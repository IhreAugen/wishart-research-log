"""Independent equality check: Haar/trace integration vs QR/GIG recurrence at N=2."""
import sympy as S,math,json
from pathlib import Path
from verify_arbitrary_scalar_threshold import moment
from verify_detvalue_integer_powers import E,g,Z,w
x,y,t,e=S.symbols("x y t e")
checks=0
for h in [1,2,3,4,5,6]:
    M,M1,M2,_=moment(2,h)
    for L,u,z,rho in [(2,S.Rational(-5,3),S.Rational(2,3),S.Rational(9,10)),(3,S.Rational(1,2),S.Rational(3,2),S.Rational(-7,10))]:
        W=z*z*(x*t+y*(1-t));ms,m1,m2=[p.subs(w,W) for p in [M,M1,M2]]
        s0=W/(z*z)
        H0=(2+u*u*s0)*ms+(4*rho*rho+4*rho*u*z*s0)*m1+4*rho*rho*W*m2
        H1=(x*(1-t)+y*t)*(ms+2*rho*rho*m1)+x*y*(u*u*ms+4*rho*u*z*m1+4*rho*rho*z*z*m2)
        H=S.expand(sum(c*S.rf(S.Rational(1,2),j[0])/S.factorial(j[0]) for j,c in S.Poly(H0+L*L*H1,t).terms()))
        P,rem,vs=S.symmetrize(H,[x,y],formal=True);assert rem==0
        e1,e2=[v[0] for v in vs]
        p1=S.expand(sum(c*2**j[0]*math.factorial(j[0]) for j,c in S.Poly(P.subs({e1:2*g+e,e2:g*g}),e).terms()))
        # Direct QR: H0(s) is polynomial in s=W/z^2; H1 conditional X²→1.
        qr0=E((2+u*u*w/z**2)*M+(4*rho*rho+4*rho*u*w/z)*M1+4*rho*rho*w*M2)
        G=M+2*rho*rho*M1
        qr1=E(G)+g*g*E(G,-1)+g*g*E(u*u*M+4*rho*u*z*M1+4*rho*rho*z*z*M2)
        p2=S.expand((qr0+L*L*qr1).subs(Z,z*z))
        assert S.expand(p1-p2)==0,(h,L,u,z,rho)
        checks+=1
out=dict(exact_complete_polynomial_matches=checks,powers=[1,2,3,4,5,6],covariance_loading_fixtures=2)
Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n")
print(out)
