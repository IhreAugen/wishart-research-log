"""Floating test of the remaining h>1, saturated m=1 Schur coefficient criterion.
Not a proof; optimization over deterministic mean parameters only.
"""
import numpy as np,json
from scipy.special import hyp1f1
from pathlib import Path
def rates(N,h,w):
    a=N/2
    H=[hyp1f1(j-h,a+j,-w/2) for j in range(4)]
    s=h/N*H[1]/H[0];r=(h-1)/(N+2)*H[2]/H[1];q=(h-2)/(N+4)*H[3]/H[2]
    return s,r,r*(q-r)
def run():
    out=[]
    ws=np.r_[0,np.geomspace(1e-5,1e4,130)]
    for N in [4,5,6,8,12]:
      best=(-1,None)
      for h in np.r_[1.001,1.01,1.1,1.25,1.5,1.75,2.,2.5,3.,5.,10.,20.,40.,80.,120.]:
       for w in ws:
        s,r,rp=rates(N,h,w)
        if not np.isfinite(s+r+rp):continue
        A=s-r
        for c in [.5,.9,.99,.999999]:
         theta=np.linspace(0,1,41);v=w*theta
         # target a=(positive magnitude), negative inner bound z=-sqrt(av)
         sizes=np.linspace(0,1.2,41)[:,None]*2*np.sqrt(c*v)[None,:]*max(s,r)
         # makes grid include a=optimal for both H and H_w approximately
         H=1+(sizes-2*np.sqrt(c*v)*s)**2+2*c*s-4*c*v*s*A
         Hw=1+(sizes-2*np.sqrt(c*v)*r)**2+2*c*r+4*c*v*rp
         score=4*c*A/Hw+4*c*s*A*(w-v)/H
         j=np.unravel_index(np.nanargmax(score),score.shape);q=float(score[j])
         if q>best[0]:best=(q,dict(N=N,h=float(h),w=float(w),c=c,theta=float(theta[j[1]]),sqra=float(sizes[j]),H_over_M=float(H[j]),Hw_over_Mp=float(Hw[j]),s=float(s),r=float(r),rp=float(rp),score=q))
      print(best,flush=True);out.append(best[1])
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
