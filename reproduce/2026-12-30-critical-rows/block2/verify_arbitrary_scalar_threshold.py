"""Exact algebra audits for the real-power saturation theorem, and finite N=4,h=4 counterexample."""
import sympy as S
import itertools,math,json,random
from fractions import Fraction as F
from verify_unit_targets_fullgram import raw
from pathlib import Path
from functools import lru_cache

@lru_cache(None)
def moment(N,h):
    w=S.Symbol("w")
    # Noncentral chi-squared integer moment via cumulant recurrence.
    mu=[S.Integer(1)]
    for p in range(1,h+1):
        mu.append(S.expand(sum(math.comb(p-1,j-1)*2**(j-1)*math.factorial(j-1)*(N+j*w)*mu[p-j] for j in range(1,p+1))))
    return tuple(S.diff(mu[h],w,i) for i in range(4))

def subset(N,T,rho,h):
    k=T.rows-1; w=T[k,k]; ans=0
    M,M1,M2,_=[q.subs("w",w) for q in moment(N,h)]
    for j in range(k):
        m=N-j; c=math.prod(range(N-k+1,m))
        for I in itertools.combinations(range(k-1),j):
            if j:
                X=T.extract(I,I);D=X.det()
                if D==0:continue
                U=T.extract(I,[k-1,k]);Q=T.extract([k-1,k],[k-1,k])-U.T*X.inv()*U
            else:D=1;Q=T.extract([k-1,k],[k-1,k])
            H=(m+Q[0,0])*M+(2*m*rho**2+4*rho*Q[0,1])*M1+4*rho**2*Q[1,1]*M2
            ans+=c*D*H
    return S.factor(ans)

def main():
    N,h,t,x,z=S.symbols("N h t x z");T=N+t
    U=(T+2*h)/(4*(T+2*h+h*t));f=(1+2*x)*((1-T*x)/(2*t*T*x)-h/(T*(T+2*h)))
    P=S.factor((S.diff(U,t)-f.subs(x,U))*4*t*T*(T+2*h)*(T+h*t+2*h)**2)
    p5=S.Poly(P.subs(N,5+z),z,h,t)
    assert min(p5.coeffs())>0
    assert S.expand(P.subs(N,4)-t*(t+4)*(4*(3-h)*(h+2)**2+(8*h**2+28*h+24)*t+(2*h**2+5*h+3)*t**2))==0
    assert S.factor(S.diff(f,x)+1/(2*t*T*x**2)+1/t+2*h/(T*(T+2*h)))==0
    s=h/4;r=(h-1)/6;A=s-r;B=1+2*r;C=1+2*s
    sp=-s*A;rp=r*((h-2)/8-r);Ap=sp-rp;Bp=2*rp
    assert S.simplify(4*(Ap*B-A*Bp)/B**2+4*s*A/C-(h-3)/24)==0
    # Strict SPD residual correlation; X is deterministic conditional mean loading.
    N=4;h=4;rho=S.Rational(999,1000); z0=S.Rational(2,5);ad=S.Rational(-37,20);b=S.Rational(91,100);ell=b-1
    eps=S.Rational(1,1000);L=100
    X=S.zeros(4,5)
    for i in range(3):X[i,i]=L
    X[3,3]=eps;X[0,4]=z0;X[3,4]=eps/ad
    q=S.Matrix([ell/z0,0,0,ad/eps])
    D=X.T*X;v=X.T*q
    step=S.Rational(1,10**12)
    before=subset(N,D,rho,h);after=subset(N,D+step*v*v.T,rho,h)
    negative=S.factor(after-before)
    assert negative<0,(float(negative),float(negative/L**6/step))
    raw_matches=0
    increments=0
    rng=random.Random(30261230)
    for N0,k0 in [(1,1),(2,1),(2,2),(3,1),(3,2)]:
        for h0 in [2,3,4]:
            for _ in range(2):
                X0=S.Matrix([[S.Rational(rng.randint(-2,2),2) for _ in range(k0+1)] for _ in range(N0)])
                rho0=S.Rational(rng.choice([-9,-5,0,5,9]),10)
                a0=raw([[F(str(z)) for z in row] for row in X0.tolist()],F(str(rho0)),h0)
                b0=subset(N0,X0.T*X0,rho0,h0)
                assert a0==b0,(N0,k0,h0,a0,b0)
                raw_matches+=1
    for N0 in range(2,7):
        for k0 in range(1,N0+1):
            for r0 in [1,k0,N0]:
                for h0 in [2,3,4,8,16]:
                    if N0==k0==r0 and (N0<=3 or (N0==4 and h0>3)):continue
                    X0=S.Matrix([[S.Rational(rng.randint(-3,3),2) for _ in range(k0+1)] for _ in range(r0)])
                    q0=S.Matrix([rng.randint(-3,3) for _ in range(r0)])
                    rho0=S.Rational(rng.choice([-99,-9,0,9,99]),100)
                    T0=X0.T*X0;v0=X0.T*q0
                    assert subset(N0,T0+v0*v0.T,rho0,h0)>=subset(N0,T0,rho0,h0)
                    increments+=1
    result=dict(raw_wick_matches=raw_matches,rank_one_increments=increments,N5_coefficient_count=len(p5.coeffs()),N5_minimum_coefficient=int(min(p5.coeffs())),N4_barrier_factor=str(S.factor(P.subs(S.Symbol('N'),4))),N4_score_slope="(h-3)/24",negative_example=dict(N=N,k=N,r=N,h=h,rho=str(rho),loading=X.tolist().__str__(),direction=str(q.T),step=str(step),normalized_difference=float(negative/L**6/step),exact_difference=str(negative)))
    Path(__file__).with_suffix(".json").write_text(json.dumps(result,indent=2)+"\n")
    print(result)
if __name__=="__main__": main()
