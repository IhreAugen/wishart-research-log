"""Exact reproducer for the aligned correlated Wishart cubic certificate.

The universal theorem is the analytic proof in round9_proof.md. Finite
polynomial checks below supplement, but do not replace, that proof.
Dependencies: Python 3 and SymPy (1.14.0 used). No network or random scans.
"""
import json
import sympy as S

checks = {}

def eq(name, lhs, rhs=0):
    residual = S.factor(S.together(lhs-rhs))
    checks[name] = bool(residual == 0)
    if residual != 0:
        raise AssertionError((name, residual))

def positive(name, value):
    value = S.factor(value)
    checks[name] = bool(value > 0)
    if not checks[name]:
        raise AssertionError((name, value))

x, q, p, alpha, U, w, T, s, z = S.symbols(
    'x q p alpha U w T s z', real=True)
t = 1+w*x
logh = p*S.log(t-U*T)+(q-p-1)*S.log(t)
l1 = S.diff(logh, x).subs(x, 0)
l2 = S.diff(logh, x, 2).subs(x, 0)
eq('integrand_log_derivative_1', l1,
   (z-(1-q)*w).subs(z,p*(s-w)).subs(s,w/(1-U*T)))
eq('integrand_log_derivative_2', l2,
   (-z*(s+w)+(1-q)*w*w).subs(z,p*(s-w)).subs(s,w/(1-U*T)))
L1 = z-(1-q)*w
L2 = -z*(s+w)+(1-q)*w*w
sos = ((z+1-S.Rational(3,2)*w)**2+(1-w*w)/4
       +q*w*(2*z+3*(1-w)+q*w)+z*(1-s))
eq('general_SOS', L1**2+L2+3*L1+S.Rational(5,4), sos)
eq('C2_integrand', L1+1, z+1-(1-q)*w)
eq('U_zero_SOS', sos.subs({w:1,s:1,z:0}), q*q+S.Rational(1,4))
logj = p*S.log(t-U*T)+(q-p-2)*S.log(t)
eq('q_between_1_and_2_integrand', S.diff(logj,x).subs(x,0),
   (z-(2-q)*w).subs(z,p*(s-w)).subs(s,w/(1-U*T)))

# Polynomial coefficient identity supporting the general termwise proof.
for r in (1,2,3):
    for n in (0,1,2,4,7):
        eq(f'shift_coefficient_r{r}_n{n}',
           S.ff(q-n,r)*S.rf(-q,n), S.ff(q,r)*S.rf(r-q,n))

# Complete finite-p derivative formulas, with symbolic q and alpha.
for pn in (1,2,4):
    moment = sum(S.rf(-q,n)*S.rf(-pn,n)*U**n*t**(q-n)
                 /(S.rf(alpha,n)*S.factorial(n)) for n in range(pn+1))
    for r in (1,2,3):
        expected = S.ff(q,r)*w**r*sum(
            S.rf(r-q,n)*S.rf(-pn,n)*U**n
            /(S.rf(alpha,n)*S.factorial(n)) for n in range(pn+1))
        eq(f'full_derivative_p{pn}_r{r}',
           S.diff(moment,x,r).subs(x,0), expected)

# Aligned geometry; beta and D represent positive scalar quadratic forms.
beta, D, lam, B, rho, sigma = S.symbols('beta D lam B rho sigma', real=True)
eq('aligned_rho',
   (lam**2*D+lam**2*D**2/(beta-D)).subs(D,beta*U),
   lam**2*beta*U/(1-U))
eq('aligned_U_curve',
   (D-x*lam**2*D**2/(1+x*lam**2*D))/beta,
   D/(beta*(1+x*lam**2*D)))

# Sharpness at alpha=1: exact general-p formulas and finite polynomial check.
L = p-(p+1)*w
J = -p+(p+1)*w*w
A = (p+1)*U-1
Q = (p+1)*(p+2)*U*U-4*(p+1)*U+2
eq('sharpness_g2_ratio', L.subs(w,1-U), A)
eq('sharpness_g3_ratio', (L*L+J).subs(w,1-U), Q)
required = 1+(p+1)*U-(p+1)*(p+2)*U*U
eq('sharpness_required_c', -Q-3*A, required)
eq('sharpness_square', S.Rational(5,4)-required,
   (p+1)*(p+2)*(U-1/(2*(p+2)))**2+1/(4*(p+2)))
eq('sharpness_maximizer', S.diff(required,U).subs(U,1/(2*(p+2))))
eq('sharpness_maximum', required.subs(U,1/(2*(p+2))),
   1+(p+1)/(4*(p+2)))
eq('sharpness_supremum', S.limit(required.subs(U,1/(2*(p+2))),p,S.oo),
   S.Rational(5,4))
for pn in (1,2,4,7):
    F = sum(S.rf(-q,n)*S.rf(-pn,n)*U**n/S.factorial(n)**2
            for n in range(pn+1))
    G = S.diff(F,q).subs(q,0)
    eq(f'binomial_boundary_p{pn}', U*S.diff(G,U),1-(1-U)**pn)

m1,m2,m3 = S.symbols('m1 m2 m3')
H = (alpha+2)*sigma
tilt = m3+3*H*m2+3*(alpha+1)*(alpha+2)*sigma**2*m1
compensated = ((m3+3*rho*m2+S.Rational(5,4)*rho*rho*m1)
    +3*(H-rho)*(m2+rho*m1)
    +(3*H*((alpha+1)*sigma-rho)+S.Rational(7,4)*rho*rho)*m1)
eq('homogeneous_cubic_tilt', tilt, compensated)

def finite_derivatives(pn, qv, av, Uv, Bv):
    return [S.factor(Bv**r*sum(
        S.rf(-qv,n)*S.rf(-pn,n)*Uv**n*S.ff(qv-n,r)
        /(S.rf(av,n)*S.factorial(n)) for n in range(pn+1)))
        for r in range(4)]

# Genuine k=2 example, including an aligned nonzero correlation vector.
Af = S.Matrix([[2,1],[1,3]])
bf = S.Matrix([1,1])
Sf = Af.row_join(bf).col_join(S.Matrix([[1,1,2]]))
vf = S.Matrix([1,1,0])
full = Sf.row_join(vf).col_join(S.Matrix([[1,1,0,2]]))
for n in range(1,5):
    positive(f'k2_full_leading_minor_{n}', full[:n,:n].det())
rhof = (vf.T*Sf.inv()*vf)[0]
Bf = (bf.T*Af.inv()*bf)[0]
Uf = Bf/2
eq('k2_rho', rhof,S.Rational(6,7))
eq('k2_U', Uf,S.Rational(3,10))
eq('k2_B_relation', Bf,(1-Uf)*rhof)
ds = finite_derivatives(2,S.Rational(1,3),2,Uf,Bf)
k2_C2 = S.factor((ds[2]+rhof*ds[1])/ds[0])
k2_C3 = S.factor((ds[3]+3*rhof*ds[2]+S.Rational(5,4)*rhof*rhof*ds[1])/ds[0])
k2_tilt = S.factor((ds[3]+24*ds[2]+144*ds[1])/ds[0])
positive('k2_C2_positive',k2_C2)
positive('k2_C3_positive',k2_C3)
positive('k2_actual_cubic_positive',k2_tilt)

# Finite positive-exponent example refuting c=6/5, but not c=5/4.
ds = finite_derivatives(4,S.Rational(1,10000),S.Rational(1001,1000),
                        S.Rational(1,12),S.Rational(11,12))
need = S.factor(-(ds[3]+3*ds[2])/ds[1])
negative = S.factor((ds[3]+3*ds[2]+S.Rational(6,5)*ds[1])/ds[0])
positive_c = S.factor((ds[3]+3*ds[2]+S.Rational(5,4)*ds[1])/ds[0])
positive('finite_example_required_gt_6_over_5',need-S.Rational(6,5))
positive('finite_example_6_over_5_certificate_negative',-negative)
positive('finite_example_5_over_4_certificate_positive',positive_c)
eq('finite_example_exact_coefficient',need,
   S.Rational(206340968207722031648442121567,170796248430835790491200000000))

print(json.dumps({
    'status':'PASS', 'sympy_version':S.__version__,
    'exact_check_count':len(checks), 'checks':checks,
    'k2_example':{'C2_over_M':str(k2_C2),'C3_over_M':str(k2_C3),
                  'actual_cubic_bracket_over_M':str(k2_tilt)},
    'finite_c6_over_5_counterexample':{'required_coefficient':str(need),
        'C6_over_5_over_M':str(negative),'C5_over_4_over_M':str(positive_c)},
    'scope':'Aligned correlated slice with Sigma_yz=0; c=5/4 sufficient and uniform sharpness including k=1',
    'global_5_over_4':'unproved', 'full_correlated_s3':'open in this work',
    'novelty':'unestablished', 'formal_proof':False,
},indent=2))
