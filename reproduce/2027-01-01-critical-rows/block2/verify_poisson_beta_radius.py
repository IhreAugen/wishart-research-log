import math,json
import numpy as np
from scipy.special import hyp1f1,betainc
from scipy.stats import poisson
from scipy.integrate import quad
from pathlib import Path
from itertools import product
rows=[]
for a,c,lam in [(1,0,1),(1.3,0,.6),(2.8,0,3),(.5,.5,1.5),(.23,1.1,1),(.8,.3,2)]:
 for x in [.1,1.3,4.,12.]:
  quant=np.linspace(.001,.999,80);y=x*quant
  js=np.arange(0,int(poisson.ppf(1-1e-13,lam*x))+1);pw=poisson.pmf(js,lam*x)
  def cdf(x,Y):
   if Y>=x:return 1.
   j=np.arange(0,int(poisson.ppf(1-1e-13,lam*x))+1);w=poisson.pmf(j,lam*x)
   sh=j+c;return np.sum(w[sh>0]*betainc(a,sh[sh>0],Y/x))
  f=np.array([cdf(x,Y) for Y in y]);g=np.array([cdf(x*1.001,Y) for Y in y]);delta=(g-f).max()
  assert delta<2e-12
  row=dict(a=a,c=c,lambda_=lam,x=x,max_CDF_change=float(delta))
  if c==0:
   max_error=0
   for k in range(0,len(quant),13):
    Y=y[k];dens=lambda t:a*lam*np.exp(-lam*t)*(t/x)**(a-1)*hyp1f1(1-a,2,-lam*(x-t))
    v=quad(dens,0,Y,epsabs=1e-12,epsrel=1e-11)[0];max_error=max(max_error,abs(v-f[k]))
   assert max_error<1e-10;row['density_CDF_error']=max_error
  rows.append(row)
# Violations at A<1 near endpoint, exact derivative proof in note.
fail=[]
for a,c in [(.3,0),(.7,0),(.2,.4)]:
 x=1;lam=.8;y=.999999*x
 def cdf(X):
  j=np.arange(0,60);w=poisson.pmf(j,lam*X);sh=j+c
  return np.sum(w[sh>0]*betainc(a,sh[sh>0],y/X))
 # c=0 has jump at y=x; for fixed cutoff just below x the sign criterion applies.
 if c==0:assert cdf(x+.000001)>cdf(x)
 fail.append([a,c,cdf(x+.000001)-cdf(x)])
print('Poisson-Beta independent CDF comparisons:',len(rows)*80,'cases. Density replay',max(t.get('density_CDF_error',0) for t in rows),'A<1 probes',fail,flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(rows=rows,small_shape_probes=fail),indent=2)+'\n')
