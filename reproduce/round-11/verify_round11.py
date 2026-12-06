if not __debug__:
    raise RuntimeError("Run exact verifier without Python -O")
import sympy as S, json
from pathlib import Path
q,d,B,D,s,x,c,r,zeta,rho,a,sigma=S.symbols('q d B D s x c r zeta rho a sigma',real=True)
checks={}
def zero(name,expr):
 checks[name]=bool(S.simplify(expr)==0)
 assert checks[name],name
l=1-q; y=d*D+l*B
R=d*(1-d)*D**2+2*d*q*B*D+q*(1-q)*B**2
log2=d*((B+D)**2-B**2)+l*B**2
zero('negative_exponent_variance',log2-y**2-R)
zero('negative_exponent_SOS',y**2+log2-3*y+S.Rational(5,4)-(2*(y-S.Rational(3,4))**2+S.Rational(1,8)+R))
zero('y_upper_bound_slack',1-y-((1-d)*(1-B)+q*B+d*(1-B-D)))
H=(1+B*x-c)**(-d)*(1+B*x)**(q+d-1)
zero('negative_log_first',S.diff(-d*S.log(1+B*x-c)+(q+d-1)*S.log(1+B*x),x).subs(x,0)+d*(B/(1-c)-B)+(1-q)*B)
zero('negative_log_second',S.diff(-d*S.log(1+B*x-c)+(q+d-1)*S.log(1+B*x),x,2).subs(x,0)-(d*((B/(1-c))**2-B**2)+(1-q)*B**2))
L=zeta-(1-q)*B
zero('positive_exponent_SOS',L**2-zeta*(s+B)+(1-q)*B**2+3*L+S.Rational(5,4)-((zeta+1-3*B/2)**2+(1-B**2)/4+q*B*(2*zeta+3*(1-B)+q*B)+zeta*(1-s)))
for i,(Q,P,BB,SS) in enumerate([(S.Rational(1,3),S.Rational(1,2),S.Rational(1,2),S.Rational(3,4)),(0,0,S.Rational(1,4),S.Rational(3,4)),(1,1,S.Rational(1,2),1),(S.Rational(3,4),S.Rational(1,4),S.Rational(1,3),S.Rational(5,6))]):
 vals={q:Q,d:1-P,B:BB,D:SS-BB}
 yy=y.subs(vals); RR=R.subs(vals); expr=(y**2+log2-3*y+S.Rational(5,4)).subs(vals)
 checks[f'rational_case_{i}']=bool(0<=yy<=1 and RR>=0 and expr>=S.Rational(1,8)); assert checks[f'rational_case_{i}']
u0,u1,T=S.symbols('u0 u1 T')
zero('rho_geometry',B+B*u1/(1-u0-u1)-B*(1-u0)/(1-u0-u1))
zero('slope_upper_geometry',B/(1-u1/(1-u0))-B*(1-u0)/(1-u0-u1))
# coefficientwise contiguous identity, arbitrary real p via factor relation
for n in range(8):
 zero(f'contiguous_coefficient_{n}',(q-n)*S.rf(-q,n)-q*S.rf(1-q,n))
f1,f2,f3=S.symbols('f1 f2 f3'); hh=(a+2)*sigma
zero('cubic_tilt',f3+3*hh*f2+3*(a+1)*(a+2)*sigma**2*f1-((f3+3*rho*f2+S.Rational(5,4)*rho**2*f1)+3*(hh-rho)*(f2+rho*f1)+(3*hh*((a+1)*sigma-rho)+S.Rational(7,4)*rho**2)*f1))
A=S.eye(2); b=S.Matrix([S.Rational(1,2),0]); v=S.Matrix([S.Rational(1,3),S.Rational(1,4)]); SS=A.row_join(b).col_join(b.T.row_join(S.Matrix([[1]]))); vv=v.col_join(S.Matrix([0])); full=SS.row_join(vv).col_join(vv.T.row_join(S.Matrix([[1]])))
minors=[full[:i,:i].det() for i in range(1,5)]
checks['unaligned_geometry']=bool(S.Matrix.hstack(b,v).det()!=0 and all(t>0 for t in minors)); assert checks['unaligned_geometry']
rv=(vv.T*SS.inv()*vv)[0]; zero('example_rho',rv-S.Rational(91,432))
out={'status':'PASS','exact_checks':len(checks),'checks':checks,'example_full_leading_minors':list(map(str,minors)),'example_rho':str(rv),'formal_proof':False}
Path(__file__).with_name('verification.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
