if not __debug__: raise RuntimeError('Run without -O')
import sympy as S,json
from pathlib import Path
checks={}
def zero(name,e):
 checks[name]=bool(S.simplify(e)==0);assert checks[name],name
U,C,le,ly,me,my,te,ty,tz,he,hy,hc=S.symbols('U C le ly me my te ty tz he hy hc',positive=True)
L=S.Matrix([le,ly]);M=S.Matrix([me,my]);T=S.Matrix([[te,tz],[tz,ty]]);H=S.Matrix([[he,hc],[hc,hy]])
W=S.Matrix([[U,U*le,U*ly],[U*le,te+U*le**2,tz+U*le*ly],[U*ly,tz+U*le*ly,ty+U*ly**2]])
Sig=S.Matrix([[C,C*me,C*my],[C*me,he+C*me**2,hc+C*me*my],[C*my,hc+C*me*my,hy+C*my**2]])
zero('block_determinant',W.det()-U*T.det())
zero('scale_determinant',Sig.det()-C*H.det())
coords=S.Matrix([U,U*le,U*ly,te+U*le**2,tz+U*le*ly,ty+U*ly**2]);variables=[U,le,ly,te,tz,ty]
zero('block_jacobian_r1',coords.jacobian(variables).det()-U**2)
zero('block_trace',(Sig.inv()*W).trace()-(U/C+(H.inv()*T).trace()+U*((L-M).T*H.inv()*(L-M))[0]))
zero('det_A_identity',W[:2,:2].det()-U*te)
zero('rho_inverse',Sig.inv()[1,1]-1/(he-hc**2/hy))
b,t,delta,z,beta=S.symbols('b t delta z beta',positive=True)
HH=S.Matrix([[b+beta**2*hy,beta*hy],[beta*hy,hy]]);TT=S.Matrix([[delta+z*z/t,z],[z,t]])
zero('conditional_2x2_determinant',TT.det()-t*delta)
zero('conditional_2x2_trace',(HH.inv()*TT).trace()-(delta/b+(z-beta*t)**2/(b*t)+t/hy))
q,u,x,rho,alpha,sigma=S.symbols('q u x rho alpha sigma',real=True)
for j in (1,2,3):
 for n in range(8):
  zero(f'confluent_derivative_j{j}_n{n}',S.ff(q-n,j)*S.rf(-q,n)-S.ff(q,j)*S.rf(j-q,n))
logJ=(q-1)*S.log(1+x)-u/(1+x);L1=S.diff(logJ,x).subs(x,0);L2=S.diff(logJ,x,2).subs(x,0)
zero('first_integrand_log1',L1-(q-1+u));zero('first_integrand_log2',L2-(1-q-2*u))
zero('first_integrand_C2',L1+1-(q+u))
zero('first_integrand_C3',L1**2+L2+3*L1+S.Rational(5,4)-((u+q-S.Rational(1,2))**2+q))
logK=(q-2)*S.log(1+x)-u/(1+x)
zero('second_integrand_compensation',S.diff(logK,x).subs(x,0)+(2-q)-u)
g=(1+rho*x)**q
zero('fixed_q_sharpness',S.diff(g,x,3).subs(x,0)+(2-q)*rho*S.diff(g,x,2).subs(x,0))
f1,f2,f3=S.symbols('f1 f2 f3');hh=(alpha+2)*sigma
zero('cubic_tilt_decomposition',f3+3*hh*f2+3*(alpha+1)*(alpha+2)*sigma**2*f1-((f3+3*rho*f2+S.Rational(5,4)*rho**2*f1)+3*(hh-rho)*(f2+rho*f1)+(3*hh*((alpha+1)*sigma-rho)+S.Rational(7,4)*rho**2)*f1))
# Polynomial noncentral moments q=0,1,2,3 from Poisson/gamma formula.
nu,lam=S.symbols('nu lam',positive=True)
for Q in (0,1,2,3,4):
 mom=2**Q*S.rf(nu,Q)*sum(S.rf(-Q,n)*(-lam/2)**n*b**(Q-n)/(S.rf(nu,n)*S.factorial(n)) for n in range(Q+1))
 for j in (1,2,3):
  expected=2**Q*S.rf(nu,Q)*S.ff(Q,j)*sum(S.rf(j-Q,n)*(-lam/2)**n*b**(Q-j-n)/(S.rf(nu,n)*S.factorial(n)) for n in range(max(Q-j,0)+1))
  zero(f'integer_noncentral_q{Q}_j{j}',S.diff(mom,b,j)-expected)
output={'status':'PASS','exact_checks':len(checks),'checks':checks,'formal_proof':False}
Path(__file__).with_name('verification.json').write_text(json.dumps(output,indent=2)+'\n');print(json.dumps(output,indent=2))
