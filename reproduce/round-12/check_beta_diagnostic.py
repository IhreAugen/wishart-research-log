import mpmath as mp,json
from pathlib import Path
mp.mp.dps=70
u0=mp.mpf(9)/100;u1=mp.mpf(4)/25;B=mp.mpf(75)/91;alpha=mp.mpf(2);U=u0+u1
out=[]
for q,p in [(mp.mpf(3)/2,mp.mpf(3)/2),(mp.mpf(4)/3,mp.mpf(1))]:
 def m(x):
  t=1+B*x
  return t**q*mp.hyp2f1(-q,-p,alpha,u0+u1/t)
 direct=[mp.diff(m,0,j) for j in (2,3)]
 coeff=[mp.mpf(1),2*u0*p/alpha,u0**2*p*(p-1)/(alpha*(alpha+1))]
 vals=[]
 for order in range(2):
  def mean(j):
   r=p-j;aa=2-q;bb=alpha+j-aa
   def f(T):
    base=(1-U*T)**r;c=u1*T/(1-u0*T);ss=B/(1-c)
    L=r*(ss-B)+(q-2)*B
    return base*(1 if order==0 else L)*T**(aa-1)*(1-T)**(bb-1)/mp.beta(aa,bb)
   return mp.quad(f,[0,mp.mpf('.25'),mp.mpf('.75'),1])
  vals.append(q*(q-1)*B**2*sum(coeff[j]*mean(j) for j in range(3) if coeff[j]!=0))
 errors=[abs(xx-yy)/max(1,abs(xx)) for xx,yy in zip(direct,vals)]
 assert max(errors)<mp.mpf('1e-30')
 C=direct[1]+direct[0];assert C>0
 out.append({'q':str(q),'p':str(p),'max_scaled_beta_error':str(max(errors)),'m2_over_M':str(direct[0]/m(0)),'compensated_m3_over_M':str(C/m(0))})
result={'status':'PASS','mpmath_dps':mp.mp.dps,'cases':out,'diagnostic_only':True,'certified_error_bound':False}
Path(__file__).with_name('beta_diagnostic.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
