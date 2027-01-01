"""Exploratory h=2 conditional scalar-first derivative, wide real q.
Exact expression from two derivatives of Gaussian scalar Laplace tilt;
float grid only, any negative sign needs independent replay.
"""
from pathlib import Path
import json
import numpy as np
from scipy.special import hyp1f1

def score(n,q,w,b,d,eta):
 fac=1.;F=[]
 for j in range(4):
  if j:fac*= (q-j+1)/(n+2*(j-1))
  F.append(fac*hyp1f1(j-q,n/2+j,-w/2))
 f,fp,fpp,f3=F
 l=-n-2*q*eta-b*b*w
 l2=2*n+q*(8*eta-4*eta**2)+4*b*b*w
 w1=2*w*(d*d-2*b*d);dw1=2*(d*d-2*b*d)
 w2=8*w*((eta-1)*(d*d-2*b*d)+b*b*eta);dw2=w2/w
 A=l*l+l2;B=2*l*w1+w2;C=w1*w1
 da=-2*l*b*b+4*b*b;db=-2*b*b*w1+2*l*dw1+dw2;dc=2*w1*dw1
 terms=np.array([da*f,A*fp,db*fp,B*fpp,dc*fpp,C*f3])
 return float(sum(terms)/max(1e-300,sum(abs(terms))))
def main():
 rng=np.random.default_rng(20261231);out=[];bad=[];finite=0;invalid=0
 for n in [2,3,4,5]:
  for q in [.05,.2,.5,.8,1.2,1.5,2.5,4.5,10.5,20.5]:
   m=(1,None)
   for i in range(1000):
    w=10**rng.uniform(-5,4);b=10**rng.uniform(-4,4)*rng.choice([-1.,1.])
    eta=1-10**rng.uniform(-8,0) if i%2 else rng.uniform(0,1)
    d=np.sqrt(eta)*(rng.choice([-1.,1.]) if i%3 else np.sqrt(eta)*rng.uniform(-1,1))
    s=score(n,q,w,b,d,eta)
    if np.isfinite(s):finite+=1
    else:invalid+=1;continue
    if s<m[0]:m=(s,[w,b,d,eta])
    if s<-1e-7:bad.append([n,q,s,w,b,d,eta])
   out.append(dict(n=n,q=q,min=m[0],params=m[1]))
 print('minimum',min(out,key=lambda a:a['min']),'negative',len(bad))
 Path(__file__).with_suffix('.json').write_text(json.dumps(dict(results=out,negative=bad[:30],finite=finite,invalid=invalid),indent=2)+'\n')
if __name__=='__main__':main()
