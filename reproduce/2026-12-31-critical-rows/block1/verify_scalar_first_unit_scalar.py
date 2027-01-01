"""Independent projection quadrature for fractional wide exponents (N=k=2).
Uses B1 uniform orientation and projects B2 onto its normal, no noncentral
determinant Laplace identity in the replay. Only numerical verification.
"""
import math,json
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import hyp1f1,gamma,roots_chebyt

def formula(q,t,a,b,c1,c2):
 w=(a*t)**2;f=hyp1f1(-q,1,-w/2);fp=q/2*hyp1f1(1-q,2,-w/2)
 eta=c1*c1+c2*c2
 return (2+2*q*eta+b*b*t*t)*f+t*t*(4*b*c2*a-2*(c2*a)**2)*fp
def projected(q,t,a,b,c1,c2,nodes):
 # n direction cosine cos; y normal mean a*t*sin where sin^2=1-cos^2.
 # The odd cross term b*t*c1*r*cos averages to zero.
 x,W=roots_chebyt(nodes);eta=c1*c1+c2*c2
 base=2**q*gamma(q+.5)/math.sqrt(math.pi)
 avg=0.
 for co,wt in zip(x,W):
  si=math.sqrt(max(0.,1-co*co));mu=a*t*si
  const=b*b*t*t*co*co+c1*c1*(2+2*q)+c2*c2+2*(1-eta)
  def fun(z):
   return abs(z)**(2*q)*math.exp(-.5*(z-mu)**2)/math.sqrt(2*math.pi)*(const+(b*t*si+c2*(z-mu))**2)
  term=quad(fun,-np.inf,0,epsabs=2e-9,epsrel=2e-10)[0]+quad(fun,0,np.inf,epsabs=2e-9,epsrel=2e-10)[0]
  avg+=wt/math.pi*term/base
 return avg
def main():
 ans=[]
 for q in [.1,.5,1.3,2.5,4.7]:
  for t,a,b,c1,c2 in [(.4,1.,-.8,.3,.8),(1.1,1.4,.7,-.4,.6),(1.8,.6,-1.3,.25,.9)]:
   f=formula(q,t,a,b,c1,c2);x=projected(q,t,a,b,c1,c2,32);y=projected(q,t,a,b,c1,c2,64)
   assert abs(y-f)<2e-8*max(1,abs(f)),(q,t,f,y)
   assert abs(y-x)<2e-8*max(1,abs(f))
   ans.append(dict(q=q,t=t,a=a,b=b,c1=c1,c2=c2,formula=float(f),projection32=x,projection64=y,relative_error=abs(f-y)/abs(f)))
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(results=ans,max_relative_error=max(v['relative_error'] for v in ans)),indent=2)+'\n')
 print(len(ans),'fractional independent projection checks',max(v['relative_error'] for v in ans))
if __name__=='__main__':main()
