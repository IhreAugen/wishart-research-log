from search_affine_spectral import phase_coeff,spectral
from fractions import Fraction as F
from pathlib import Path
import json,random
R=Path(__file__).parent
orig=json.loads((R/'search_affine_spectral.json').read_text())
l=[list(x) for x in orig['loadings']];e=[list(x) for x in orig['offsets']]
s,t=F(orig['s']),F(orig['t'])
def check(l,e,s=s,t=t):
    C=phase_coeff(l,e);v,d=spectral(C,s,t)
    assert isinstance(v,F) and isinstance(d,F)
    return d<0 and v>0,d
print('original exact',check(l,e))
# Greedy reduce factor count and entry absolute values, + deterministic rational spectrum simplification
changes=0
while True:
    changed=False
    for k in range(len(l)):
        ll=l[:k]+l[k+1:];ee=e[:k]+e[k+1:]
        if check(ll,ee)[0]:
            l,e=ll,ee;changed=True;changes+=1;break
    if changed:continue
    for x in (l,e):
        if changed:break
        for i in range(len(x)):
            if changed:break
            for j in range(2):
                old=x[i][j]
                for v in sorted(range(-abs(old)+1,abs(old)),key=abs):
                    x[i][j]=v
                    if check(l,e)[0]:changed=True;changes+=1;break
                if not changed:x[i][j]=old
                else:break
    if not changed:break
s,t=min([(ss,tt) for ss in [F(1,10),F(1,5),F(1,4),F(1,3),F(1,2),F(1)] for tt in [F(1),F(2),F(3),F(4)] if ss<tt and check(l,e,ss,tt)[0]],key=lambda x:(x[0].denominator+x[1].denominator,x[0].numerator+x[1].numerator))
C=phase_coeff(l,e);value,ds=spectral(C,s,t);_,dt=spectral(C,t,s)
assert ds<0 and ds+dt>=0
out=dict(loadings=l,offsets=e,s=str(s),t=str(t),value=str(value),partial_s=str(ds),partial_t=str(dt),along_fixed_gap=str(ds+dt),changes=changes,coeff={str(k):v for k,v in C.items()})
(R/'reduced_affine_counterexample.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
