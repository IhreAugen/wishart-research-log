"""Independent positive-measure increment tests at p>=1, including p=1."""
import json,numpy as np
from audit_independent import make_case,split
configs=[(4,4,.965,-.7,1.4,1.2,12.,21,.6,1.7,.35,.5),
         (2,2,.83,-.6,.4,1.1,3.,48,1.1,1.,2.8,1.2)]
rows=[]
for cfg in configs:
    case=make_case(*cfg)
    for j in (0,2):
        f0=np.mean([split(case,s+6718,17,jfixed=j) for s in range(4)])
        f1=np.mean([split(case,s+6718,17,jfixed=j+1) for s in range(4)])
        d=np.mean([split(case,s+978,17,jfixed=j,increment=True) for s in range(4)])
        err=abs(f1-f0-d)/d
        assert err<.012,(cfg,j,f0,f1,d,err)
        rows.append(dict(p=case['p'],q=case['q'],j=j,Kj=f0,Kj1=f1,positive_increment=d,relative=err))
print(json.dumps(rows,indent=2))
