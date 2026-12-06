import mpmath as mp,json
from pathlib import Path
mp.mp.dps=70
out=[]
for q in [mp.mpf('0.4'),mp.mpf('1.4'),mp.mpf('2.4'),mp.mpf('3.4')]:
 nu=mp.mpf('1.3');lam=mp.mpf('1.7');s=mp.mpf('.8');rho=1/s
 C=2**q*mp.gamma(nu+q)/mp.gamma(nu)
 def g(b):return C*b**q*mp.hyp1f1(-q,nu,-lam/(2*b))
 z=lam/(2*s)
 poi=mp.nsum(lambda n:mp.exp(-z)*z**n/mp.factorial(n)*(2*s)**q*mp.gamma(nu+n+q)/mp.gamma(nu+n),[0,mp.inf])
 err=abs(g(s)-poi)/max(1,abs(g(s)));assert err<mp.mpf('1e-60')
 der=[mp.diff(g,s,j) for j in (1,2,3)]
 C2=der[1]+rho*der[0];C3=der[2]+3*rho*der[1]+mp.mpf(5)/4*rho*rho*der[0]
 assert der[0]>0 and C2>0 and C3>0
 if q>=1:assert der[1]>0 and der[2]+max(2-q,0)*rho*der[1]>=0
 out.append({'q':str(q),'poisson_scaled_error':str(err),'derivatives':list(map(str,der)),'C2':str(C2),'C3':str(C3)})
result={'status':'PASS','dps':mp.mp.dps,'cases':out,'diagnostic_only':True,'certified_error':False}
Path(__file__).with_name('noncentral_diagnostic.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
