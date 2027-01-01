from fractions import Fraction as F
from itertools import product
import math,json
from pathlib import Path
import sympy as S
import verify_paired_peeling as Q
def main():
    out=[];ps=[(1,1,1),(2,3,2),(3,2,1),(2,2,0)]
    for p,q,h in ps:
        prev=None
        for rho in [F(0),F(1,8),F(1,4),F(1,2),F(3,4),F(7,8)]:
            Q.C[0][2]=Q.C[2][0]=rho;Q.wick.cache_clear()
            H=Q.mean(Q.mul(Q.mul(Q.power(Q.detA,2*p),Q.power(Q.detB,2*q)),Q.power(Q.RZ,h)))
            assert prev is None or H>prev
            prev=H;out.append(dict(powers=[p,q,h],rho=str(rho),moment=str(H)))
    R0=F(418343241,500)/F(21510144,125)
    # Joint density homogeneous bound M=N*p_total+sum(width_i * exponent_i)=10+12=22.
    eps=F(1,32);ratio_lower=R0*((1-eps)/(1+eps))**22;assert ratio_lower>1
    thr=math.tanh(math.log(float(R0))/44)
    r,s,t=F(1,50),F(3,10),F(-3,10)
    C=S.Matrix([[1,r,s],[r,1,t],[s,t,1]])
    assert C.det()>0
    neg=8*r*r+16*r*s*t;assert neg==F(-16,625)
    star=S.Matrix([[1,F(1,5),F(1,4)],[F(1,5),1,F(-1,3)],[F(1,4),F(-1,3),1]])
    assert all(star[:i,:i].det()>0 for i in range(1,4))
    result=dict(mode_moments=out,ratio0=str(R0),epsilon=str(eps),lower_ratio=str(ratio_lower),lower_ratio_float=float(ratio_lower),approx_max_eps_bound=thr,nonisolated_drop=str(neg),star_residual_det=str(star.det()))
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k not in ('mode_moments','lower_ratio')})
if __name__=='__main__':main()
