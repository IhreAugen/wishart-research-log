"""Exact ordinary-coefficient PSD test in (rho,tau,g) for rotated critical gap matrix."""
from sympy.polys.rings import ring
from sympy import QQ
from pathlib import Path
import json
def run(nmax=18):
  R,r,t,g=ring('rho,tau,g',QQ)
  one=R(1);zero=R(0);w=[zero];K=[one];E=[one];F=[2*g];J=[one];B=[zero];C=[zero];VW=[zero];VWE=[zero];KV=[one]
  out=[]
  for n in range(1,nmax+1):
    w.append((t*r**(n-1)+sum((w[i]*w[n-i] for i in range(1,n)),zero))/2)
    E.append(g*sum((i*w[i]*E[n-i] for i in range(1,n+1)),zero)/n)
    K.append(sum((((r+t)**i+r**i)/2+g*i*w[i])*K[n-i] for i in range(1,n+1))/n)
    WE=sum((w[i]*E[n-i] for i in range(1,n+1)),zero);WK=sum((w[i]*K[n-i] for i in range(1,n+1)),zero)
    VW.append(WE+r*VW[n-1]);VWE.append(VW[n]+r*VWE[n-1])
    KV.append(K[n]+r*KV[n-1]);J.append(KV[n]+g*VWE[n])
    F.append(g*(2*K[n]+g*WK));B.append(F[n-1]+r*B[n-1]);C.append(B[n-1]+r*C[n-1])
    det=F[n]*(J[n]+r*t*C[n])-r*t*B[n]**2
    neg=[(key,str(v)) for key,v in det.items() if v<0]
    rec=dict(h=n,terms=len(det),negative=len(neg),first_negative=neg[:3])
    out.append(rec)
    print(rec,flush=True)
  Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run()
