if not __debug__: raise RuntimeError('Do not run with -O')
import sympy as s,json
from pathlib import Path
x,q,a,u0,u1,B,z,p,c,r,d,ss,rho,sigma=s.symbols('x q a u0 u1 B z p c r d ss rho sigma')
checks={}
def zero(name,e):
 checks[name]=bool(s.simplify(e)==0); assert checks[name],name
for P in [1,2,3,5]:
 F=lambda Q,PP,AA:sum(s.rf(-Q,n)*s.rf(-PP,n)*z**n/(s.rf(AA,n)*s.factorial(n)) for n in range(PP+1)) if PP>=0 else 0
 f=F(q,P,a)
 D1=q*f-(z-u0)*s.diff(f,z)
 D2=(q-1)*D1-(z-u0)*s.diff(D1,z)
 target=q*(q-1)*(F(q-2,P,a)+2*u0*P/a*F(q-2,P-1,a+1)+(u0**2*P*(P-1)/(a*(a+1))*F(q-2,P-2,a+2) if P>=2 else 0))
 zero(f'second_contiguous_p{P}',D2-target)
for n in range(7):zero(f'contiguous_coeff{n}',(q-n)*s.rf(-q,n)-q*s.rf(1-q,n))
logH=r*s.log(1+B*x-c)+(q-2-r)*s.log(1+B*x)
zero('log_first',s.diff(logH,x).subs(x,0)-(r*(B/(1-c)-B)+(q-2)*B))
y=d*(ss-B)+(2-q)*B
zero('negative_slope_slack',1-y-((1-d)*(1-B)+(q-1)*B+d*(1-ss)))
zero('positive_slope_slack',1+r*(ss-B)+(q-2)*B-((1-B)+(q-1)*B+r*(ss-B)))
zero('geometry_rho',B+B*u1/(1-u0-u1)-B*(1-u0)/(1-u0-u1))
zero('max_slope',B/(1-u1/(1-u0))-B*(1-u0)/(1-u0-u1))
t=1+B*x;Z=u0+u1/t
zero('q1',t*(1+p*Z/a)-(t*(1+p*u0/a)+p*u1/a))
zero('q2',t**2*(1+2*p*Z/a+p*(p-1)*Z**2/(a*(a+1)))-(t**2+2*p/a*t*(u0*t+u1)+p*(p-1)/(a*(a+1))*(u0*t+u1)**2))
g=(1+rho*x)**q
zero('sharp_ratio',s.diff(g,x,3).subs(x,0)+(2-q)*rho*s.diff(g,x,2).subs(x,0))
f1,f2,f3=s.symbols('f1 f2 f3')
zero('cubic_conversion',f3+3*(a+2)*sigma*f2+3*(a+1)*(a+2)*sigma**2*f1-((f3+rho*f2)+(3*(a+2)*sigma-rho)*f2+3*(a+1)*(a+2)*sigma**2*f1))
# A genuinely unaligned scale, q=3/2,p=2 gives finite exact values.
A=s.eye(2); b=s.Matrix([s.Rational(1,2),0]);v=s.Matrix([s.Rational(1,3),s.Rational(1,4)]);SS=A.row_join(b).col_join(b.T.row_join(s.Matrix([[1]])));vv=v.col_join(s.Matrix([0]));Sigma=SS.row_join(vv).col_join(vv.T.row_join(s.Matrix([[1]])))
minors=[Sigma[:i,:i].det() for i in range(1,5)];assert all(vv>0 for vv in minors);checks['unaligned_scale_positive']=bool(s.Matrix.hstack(b,v).det()!=0)
BB=s.Rational(25,144);RR=s.Rational(91,432);tt=1+BB*x;zz=s.Rational(9,100)+s.Rational(4,25)/tt
m=tt**s.Rational(3,2)*(1+s.Rational(3,2)*zz+s.Rational(1,8)*zz**2)
m0=m.subs(x,0);der=[s.diff(m,x,j).subs(x,0) for j in (1,2,3)];C=der[2]+RR*der[1];cube=der[2]+12*der[1]+36*der[0]
for name,val in [('m1',der[0]),('m2',der[1]),('compensated_m3',C),('cubic',cube)]:checks[name+'_positive']=bool(val>0);assert checks[name+'_positive']
# smaller c=3/4 fails with admissible q=9/8 at b=0.
checks['coefficient_below_one_fails']=bool(s.Rational(9,8)-2+s.Rational(3,4)<0);assert checks['coefficient_below_one_fails']
output={'status':'PASS','exact_checks':len(checks),'checks':checks,'example':{'leading_minors':list(map(str,minors)),'m1_over_M':str(der[0]/m0),'m2_over_M':str(der[1]/m0),'compensated_m3_over_M':str(C/m0),'cubic_over_M':str(cube/m0)},'formal_proof':False}
Path(__file__).with_name('verification.json').write_text(json.dumps(output,indent=2)+'\n');print(json.dumps(output,indent=2))
