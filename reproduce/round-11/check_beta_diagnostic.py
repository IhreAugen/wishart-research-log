import mpmath as mp,json
from pathlib import Path
mp.mp.dps=70
u0=mp.mpf(9)/100;u1=mp.mpf(4)/25;B=mp.mpf(75)/91;alpha=mp.mpf(2);U=u0+u1
out=[]
for q,p in [(mp.mpf(1)/2,mp.mpf(1)/3),(mp.mpf(2)/3,mp.mpf(2)/5)]:
 def m(x):
  t=1+B*x
  return t**q*mp.hyp2f1(-q,-p,alpha,u0+u1/t)
 direct=[mp.diff(m,0,j) for j in (1,2,3)]
 vals=[]
 for order in range(3):
  def mean(r,a2):
   aa=1-q;bb=a2-aa
   def f(T):
    base=(1-U*T)**r
    c=u1*T/(1-u0*T);ss=B/(1-c); zz=r*(ss-B)
    L=zz-(1-q)*B;log2=-zz*(ss+B)+(1-q)*B**2
    fac=[1,L,L**2+log2][order]
    return base*fac*T**(aa-1)*(1-T)**(bb-1)/mp.beta(aa,bb)
   return mp.quad(f,[0,mp.mpf('.25'),mp.mpf('.75'),1])
  vals.append(q*B*(mean(p,alpha)+u0*p/alpha*mean(p-1,alpha+1)))
 errors=[abs(x-y)/max(1,abs(x)) for x,y in zip(direct,vals)]
 assert max(errors)<mp.mpf('1e-22')
 C2=direct[1]+direct[0];C3=direct[2]+3*direct[1]+mp.mpf(5)/4*direct[0]
 assert C2>0 and C3>0
 out.append({'q':str(q),'p':str(p),'max_scaled_beta_error':str(max(errors)),'C2_over_M':str(C2/m(0)),'C3_over_M':str(C3/m(0))})
result={'status':'PASS','mpmath_dps':mp.mp.dps,'cases':out,'diagnostic_only':True,'certified_error_bound':False}
Path(__file__).with_name('beta_diagnostic.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
