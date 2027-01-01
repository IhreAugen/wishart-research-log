"""Discovery-only scan: strong-loading projected derivative beyond zero normal means.
Integer p,h, rho=1. Gauss-Hermite quadrature exact algebraically for polynomial
integrands at selected orders, but floating implementation is not a certificate.
Any negative fixture must be replayed in rational arithmetic.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.special import roots_hermitenorm
X,W=roots_hermitenorm(100);W=W/np.sqrt(2*np.pi)
def moments(df,h,w,S):
 vals=[1.,(df+w)/S]
 for j in range(1,h):
  vals.append((df+w+4*j)*vals[-1]/S-2*j*(df+2*j-2)*vals[-2]/S**2)
 return vals[:h+1]
def score(n,p,h,a,b,w):
 S=n+w+2*h+b*b+1
 mu=moments(n-1,h,w,S); mup=moments(n+1,h-1,w,S)
 c=np.array([math.comb(h,j)*mu[h-j] for j in range(h+1)])
 cp=np.array([math.comb(h-1,j)*mup[h-1-j] for j in range(h)])
 v=(X+b)**2/S
 P=np.polynomial.polynomial.polyval(v,c)
 Pb=np.polynomial.polynomial.polyval(v,np.arange(1,h+1)*c[1:])*2*(X+b)/S
 Pw=h*np.polynomial.polynomial.polyval(v,cp)/S
 norm=np.maximum(1.,np.abs(a)+3)
 f=((X+a)/norm)**(2*p)
 fa=2*p/norm*((X+a)/norm)**(2*p-1)
 F=np.dot(W,f*P);Fa=np.dot(W,fa*P);Fb=np.dot(W,f*Pb);Fw=np.dot(W,f*Pw)
 first=(a*Fa+b*Fb)/2
 second=b*b*Fw*Fw/(p*F/w+Fw)
 val=(first-second)/(F+abs(first)+abs(second))
 return float(val)
def main():
 rng=np.random.default_rng(20261231)
 result=[];neg=[]
 for p in [1,2,3,4]:
  for h in [1,2,4,8,16,32,64]:
   for n in [2*p+3,2*p+4]:
    best=(1,None)
    for i in range(200):
     a,b=np.power(10.,rng.uniform(-4,2,2))*rng.choice([-1.,1.],2)
     w=10.**rng.uniform(-4,3)
     val=score(n,p,h,a,b,w)
     if val<best[0]:best=(val,(float(a),float(b),float(w)))
     if val<-1e-7:neg.append((n,p,h,a,b,w,val))
    result.append(dict(n=n,p=p,h=h,min_normalized=best[0],means=best[1]))
 print('min',min(result,key=lambda x:x['min_normalized']),'negative',len(neg),flush=True)
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(results=result,negative=neg[:50]),indent=2)+'\n')
if __name__=='__main__':main()
