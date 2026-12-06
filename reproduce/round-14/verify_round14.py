import sys
if not __debug__: raise RuntimeError("Run without Python -O")
import sympy as S
import json
from pathlib import Path
checks=[]
def eq(name,a,b):
    assert S.simplify(a-b)==0,(name,S.simplify(a-b))
    checks.append(name)
t, s, sig, u, q, nu, lam=S.symbols('t s sig u q nu lam',positive=True)
rho=1/s; delta=sig-rho
x=-2*t/(1+2*sig*t); b=s+x
A=1+2*sig*t; B=1+2*delta*t
eq('Mobius variance',b,s*B/A)
eq('variance derivative',S.diff(b,t),-2/A**2)
eq('variance limit',S.limit(b,t,S.oo),s-1/sig)
eq('exponential split',-u*A/B,-u-2*u*rho*t/B)
eq('compound Poisson exponent',-2*u*rho*t/B,(u*rho/delta)*(1/B-1))
# Check log derivative of the two equivalent beta integrands, then a fixed base point.
log_original=-2*S.log(A)+(q-1)*S.log(b)-u*s/b
log_factored=(q-1)*S.log(s)-u-(q+1)*S.log(A)-(1-q)*S.log(B)-2*u*rho*t/B
eq('beta integrand logarithmic derivative',S.diff(log_original,t),S.diff(log_factored,t))
eq('beta integrand basepoint',log_original.subs(t,0),log_factored.subs(t,0))
# Integer noncentral chi-square moments via terminating hypergeometric series.
z=S.symbols('z',positive=True)
def g(n):
    return S.expand(2**n*S.rf(nu,n)*sum(S.rf(-n,j)*(-lam/(2*z))**j/(S.rf(nu,j)*S.factorial(j)) for j in range(n+1))*z**n)
for n in range(1,7):
    eq(f'gamma derivative recurrence q={n}',S.diff(g(n),z),2*n*(nu+n-1)*g(n-1))
    eq(f'composed derivative recurrence q={n}',-S.diff(g(n).subs(z,b),t),4*n*(nu+n-1)/A**2*g(n-1).subs(z,b))
# Positive finite gamma-mixture coefficients for integers, exact rational parameters.
v=S.symbols('v')
for n in range(1,7):
    ratio=S.expand(g(n).subs({nu:S.Rational(3,2),lam:3,z:1+v})/g(n).subs({nu:S.Rational(3,2),lam:3,z:2}))
    co=S.Poly(ratio,v).all_coeffs()
    assert all(c>0 for c in co)
    checks.append(f'positive gamma mixture coefficients q={n}')
    eq(f'normalized gamma mixture q={n}',sum(co),1)
    exact=g(n).subs({nu:S.Rational(3,2),lam:3,z:2+x.subs(sig,1)})/g(n).subs({nu:S.Rational(3,2),lam:3,z:2})
    eq(f'gamma mixture reconstruction q={n}',exact,ratio.subs(v,1/(1+2*t)))
    eq(f'atom q={n}',S.limit(exact,t,S.oo),ratio.subs(v,0))
    eq(f'mean q={n}',-S.diff(exact,t).subs(t,0),2*S.diff(ratio,v).subs(v,1))
a1=(2*nu/sig)/(2*nu*s+lam)
eq('q1 ratio',g(1).subs(z,b)/g(1).subs(z,s),1-a1+a1/A)
eq('q1 example atom',(1-a1).subs({nu:S.Rational(3,2),s:2,sig:1,lam:3}),S.Rational(2,3))
eq('q1 example mean',(a1*2*sig).subs({nu:S.Rational(3,2),s:2,sig:1,lam:3}),S.Rational(2,3))
result={'status':'PASS','exact_checks':len(checks),'checks':checks,'limitations':'Finite exact identity checks, not automated verification of the analytic theorem.'}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'status':'PASS','exact_checks':len(checks)}))
