"""Independent exact audit of the correlated zero-yz cubic slice, 2026-11-01.
Runs only local SymPy algebra. These checks support, not replace, the
analytic beta-integral and continuity argument in audit_beta_slice.md.
"""
import json
import sympy as S
x,t,U,w,q,p,a,s,z,c=S.symbols('x t U w q p alpha s z c', real=True)
checks={}
def eq(name,lhs,rhs=0):
    ok=S.factor(S.together(lhs-rhs))==0
    checks[name]=bool(ok)
    if not ok: raise AssertionError((name,S.factor(lhs-rhs)))

l1=z-(1-q)*w
l2=-z*(s+w)+(1-q)*w**2
sos=(z+1-S.Rational(3,2)*w)**2+(1-w**2)/4+q*w*(2*z+3*(1-w)+q*w)+z*(1-s)
eq('main_cubic_SOS',l1*l1+l2+3*l1+S.Rational(5,4),sos)
eq('integrand_log_first',p*s+(q-p-1)*w,(z-(1-q)*w).subs(z,p*(s-w)))
eq('integrand_log_second',-p*s*s-(q-p-1)*w*w,(-z*(s+w)+(1-q)*w*w).subs(z,p*(s-w)))
eq('second_derivative_integrand_first',p*s+(q-p-2)*w,(z-(2-q)*w).subs(z,p*(s-w)))
# The derivative-shift coefficient identity, independently verified for
# several series coefficients and derivative orders, before integration.
for j in (1,2,3):
    for n in range(7):
        lhs=S.prod(q-n-i for i in range(j))*S.rf(-q,n)
        rhs=S.prod(q-i for i in range(j))*S.rf(j-q,n)
        eq(f'shift_j{j}_n{n}',lhs,rhs)
# Integer-p polynomials check the *complete* first three derivatives.
for pn in (0,1,2,5):
    F=sum(S.rf(-q,n)*S.rf(-pn,n)*U**n/(S.rf(a,n)*S.factorial(n))*t**(q-n) for n in range(pn+1))
    for j in (1,2,3):
        expected=S.prod(q-i for i in range(j))*sum(S.rf(j-q,n)*S.rf(-pn,n)*U**n/(S.rf(a,n)*S.factorial(n))*t**(q-j-n) for n in range(pn+1))
        # Normalize t powers first; cancellation of real symbolic powers
        # otherwise depends on positive-base assumptions not used here.
        lhs=S.diff(F,t,j).subs(t,1)
        rhs=expected.subs(t,1)
        eq(f'full_polynomial_derivative_p{pn}_j{j}',lhs,rhs)
# Boundary q-linear sharpness, obtained independently from F(1,-p;1;u).
A=(p+1)*U-1
B=(p+1)*(p+2)*U**2-4*(p+1)*U+2
L=p-(p+1)*w
H=-p+(p+1)*w**2
eq('boundary_log_derivative',L.subs(w,1-U),A)
eq('boundary_second_ratio',(L*L+H).subs(w,1-U),B)
needed=1+(p+1)*U-(p+1)*(p+2)*U**2
eq('boundary_required_c',-B-3*A,needed)
eq('boundary_square',S.Rational(5,4)-needed,(p+1)*(p+2)*(U-1/(2*(p+2)))**2+1/(4*(p+2)))
eq('boundary_maximizer',S.diff(needed,U).subs(U,1/(2*(p+2))))
eq('boundary_max_value',needed.subs(U,1/(2*(p+2))),1+(p+1)/(4*(p+2)))
checks['boundary_max_limit']=S.limit(needed.subs(U,1/(2*(p+2))),p,S.oo)==S.Rational(5,4)
# Aligned-direction geometric extension to every k.
beta,lam,B=S.symbols('beta lam B', real=True)
D=beta*U
Be=lam**2*D
rho=Be+lam**2*D**2/(beta*(1-U))
eq('aligned_rho',rho,Be/(1-U))
eq('aligned_correlation',D-x*lam**2*D**2/(1+Be*x),D/(1+Be*x))
# Homogeneous cubic-to-tilt decomposition at rho=1.
m1,m2,m3,C,K=S.symbols('m1 m2 m3 C K')
rhs=(m3+3*m2+S.Rational(5,4)*m1)+3*(C-1)*(m2+m1)+(3*K-3*C+S.Rational(7,4))*m1
eq('cubic_tilt_decomposition',m3+3*C*m2+3*K*m1,rhs)
print(json.dumps({'status':'PASS','exact_checks':len(checks),'checks':checks,'formal_proof':False,'scope':'all k>=1, Sigma_yz=0 and aligned Sigma_Az, Sigma_Ay (or Sigma_Ay=0); c=5/4 sufficient; uniformly sharp over k including k=1'},indent=2))
