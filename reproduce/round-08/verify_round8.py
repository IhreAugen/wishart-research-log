#!/usr/bin/env python3
"""Exact identities supporting the separate analytic round-8 proof.
This is not formal proof-assistant verification or a proof by sampling.
"""
import json
import sympy as s
x, U, p, c = s.symbols('x U p c', real=True)
checks = {}
def ck(name, lhs, rhs=0):
    ok = s.simplify(lhs-rhs) == 0
    checks[name] = bool(ok)
    if not ok:
        raise AssertionError((name, s.factor(lhs-rhs)))

S=s.Matrix([[5,1],[1,1]]); v=s.Matrix([2,0]); Sigma=s.Matrix([[5,1,2],[1,1,0],[2,0,2]])
ck('rho', (v.T*S.inv()*v)[0], 1)
ck('S_leading_minor_1',S[0,0],5)
ck('S_determinant',S.det(),4)
ck('full_determinant',Sigma.det(),4)
ck('Schur_complement',2-(v.T*S.inv()*v)[0],1)

q=s.Rational(1,1000); alpha=s.Integer(2); B=w=s.Rational(4,5)
m=(1+B*x)**q*(1+q/alpha-q*w*(1+x)/(alpha*(1+B*x)))
d=[s.diff(m,x,j).subs(x,0) for j in range(4)]
expected=[s.Rational(10001,10000), s.Rational(9001,12500000),
          -s.Rational(7992999,15625000000),s.Rational(13981004001,19531250000000)]
for j in range(4):ck('raw_derivative_'+str(j),d[j],expected[j])
C3=s.factor((d[3]+3*d[2]+s.Rational(9,8)*d[1])/d[0])
ck('negative_C3',C3,-s.Rational(341343873,39066406250000))
assert C3<0
need=s.factor(-(d[3]+3*d[2])/d[1])
ck('exact_required_coefficient',need,s.Rational(15992742249,14064062500))
assert need>s.Rational(9,8)
actual=s.factor((d[3]+24*d[2]+144*d[1])/d[0])
ck('actual_cubic_tilt_positive',actual,s.Rational(1799416034001,19533203125000))
assert actual>0

# Independent direct polynomial hypergeometric formulation for p=1.
Sinv=(S+x*v*v.T)
Bxx=Sinv[0,0];betaxx=Sinv[1,1];Uxx=Sinv[0,1]**2/(Bxx*betaxx)
ck('exact_correlation_curve',Uxx,s.Rational(1,5)/(1+s.Rational(4,5)*x))
m_alt=(Bxx/5)**q*betaxx*(1+q*Uxx/alpha)
ck('two_p1_formulas',m_alt,m)

# Boundary first-q calculation: g' as found analytically.
w=1-U
gprime=(1+x)**p/(1+w*x)**(p+1)
a1=p-(p+1)*w
a2=-p+(p+1)*w*w
ck('log_gprime_first',s.diff(s.log(gprime),x).subs(x,0),a1)
ck('gprime_second_ratio',s.diff(gprime,x,2).subs(x,0),a1*a1+a2)
req=s.expand(-(a1*a1+a2+3*a1))
ck('boundary_required_coefficient',req,1+(p+1)*U-(p+1)*(p+2)*U**2)
Ustar=1/(2*(p+2))
ck('stationary_U',s.diff(req,U).subs(U,Ustar))
ck('maximum_boundary_coefficient',req.subs(U,Ustar),1+(p+1)/(4*(p+2)))
ck('five_quarters_residual',s.Rational(5,4)-req,
   (p+1)*(p+2)*(U-Ustar)**2+1/(4*(p+2)))
ck('limit_required_coefficient',s.limit(req.subs(U,Ustar),p,s.oo),s.Rational(5,4))

# Terminating 2F1 gives an independent exact check of the q-linear formula.
q=s.symbols('q')
for P in (1,2,3,6):
    F=sum(s.rf(-q,j)*s.rf(-P,j)/(s.factorial(j)**2)*U**j for j in range(P+1))
    G=s.diff(F,q).subs(q,0)
    ck('terminating_F_Gprime_p'+str(P),s.diff(G,U),(1-(1-U)**P)/U)
    gx=s.log(1+w*x)+G.subs(U,U/(1+w*x))-G
    ck('direct_boundary_gprime_p'+str(P),s.diff(gx,x),w**(P+1)*gprime.subs(p,P))

# Direct exact cubic tilt identity coefficient extraction.
t,A,sigma,m0,m1,m2,m3=s.symbols('t A sigma m0 m1 m2 m3')
y=2*t/(1-2*sigma*t)
poly=m0+m1*y+m2*y*y/2+m3*y**3/6
series=s.series((1-2*sigma*t)**(-A)*poly,t,0,4).removeO()
ck('general_cubic_tilt',6*series.coeff(t,3),
   8*A*(A+1)*(A+2)*sigma**3*m0+24*(A+1)*(A+2)*sigma**2*m1+24*(A+2)*sigma*m2+8*m3)

out={'status':'passed','sympy_version':s.__version__,'exact_check_count':len(checks),'checks':checks,
     'counterexample':{'C3_over_M':str(C3),'required_coefficient':str(need),'actual_s3_bracket_over_M':str(actual)},
     'universal_coefficient_necessary':'c >= 5/4','five_quarters_sufficiency':'not proved',
     'general_correlated_s3':'open in this work','novelty':'unestablished'}
print(json.dumps(out,indent=2))
