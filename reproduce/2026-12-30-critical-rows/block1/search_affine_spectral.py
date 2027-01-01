"""Bounded exact-coefficient adversarial diagnostic of separate spectral monotonicity at N=r=2.
Target H is a product of integer powers of affine complex scalar norms; fixed offsets.
Search is not a certificate if no negative derivative is found.
"""
from collections import defaultdict
from fractions import Fraction as F
import itertools, math, random, json
from pathlib import Path

def times_linear(P,l,e):
    a=complex(l[0],-l[1]);b=a.conjugate();z=complex(*e)
    out=defaultdict(complex)
    for (i,j),v in P.items():
        out[i+1,j]+=a*v;out[i,j+1]+=b*v;out[i,j]+=z*v
    return dict(out)

def phase_coeff(l,e):
    P={(0,0):1+0j}
    for x,y in zip(l,e):P=times_linear(P,x,y)
    # integer coefficients, sizes bounded by 6 factors*small integers (no double rounding)
    C={k:round(v.real)**2+round(v.imag)**2 for k,v in P.items()}
    assert all(v.real==round(v.real) and v.imag==round(v.imag) for v in P.values())
    return C

def spectral(C,s,t):
    u=(s+t)**2/4
    v=(s-t)**2/4
    du=(s+t)/2;dv=(s-t)/2
    # symmetrize orientation chambers. Derivative wrt s = smaller singular value.
    p=F(0) if isinstance(s,F) else 0.0;der=p
    for (i,j),c in C.items():
        p+=c*(u**i*v**j+v**i*u**j)*(F(1,2) if isinstance(s,F) else .5)
        der+=c*((i*(u**(i-1)*v**j*du+v**(i-1)*u**j*dv) if i else 0)+(j*(u**i*v**(j-1)*dv+v**i*u**(j-1)*du) if j else 0))*(F(1,2) if isinstance(s,F) else .5)
    return p,der

def main():
    rng=random.Random(301229001)
    n=0;min_ratio=math.inf;best=None
    for f in range(40000):
        m=rng.randint(2,6)
        l=[(rng.randint(-3,3),rng.randint(-3,3)) for i in range(m)]
        if (0,0) in l:continue
        scale=rng.choice([0,1,2,3,5])
        e=[(scale*rng.randint(-3,3),scale*rng.randint(-3,3)) for i in range(m)]
        C=phase_coeff(l,e)
        for t in [.5,1,2,5,10]:
            for frac in [.05,.2,.5,.85]:
                s=t*frac;val,der=spectral(C,s,t);n+=1
                if val and der/val<min_ratio:
                    min_ratio=der/val
                    best=(l,e,s,t,val,der)
                if der< -1e-9*val:
                    v,d=spectral(C,F(str(s)),F(str(t)))
                    if d<0:
                        out=dict(found=True,checks=n,loadings=l,offsets=e,s=str(F(str(s))),t=str(F(str(t))),value=str(v),slope=str(d),coeff={str(k):v for k,v in C.items()})
                        Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(out);return
    out=dict(found=False,checks=n,min_ratio=min_ratio,best=best)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
