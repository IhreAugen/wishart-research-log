"""Independent exact replay of the final arbitrary-alpha,h/unit wide-target result.
Also checks the last coefficient's normalization cannot be replaced by p=1."""
from fractions import Fraction as F
from pathlib import Path
import random,math,json
from verify_scalar_powers import (rank_polys,sumformula,series_moment,integer_moments,
                                  fractional_integer_alpha,add,outer,scale,weights)
def last_matrix(N,a,h,rho,p):
    X,U,V,W=integer_moments(N,a,h,rho)
    X0,U0,_,_=integer_moments(N,F(0),h,rho);Xm=integer_moments(N,a-1,h,rho)[0]
    lam=2*a
    A=X-p*X0+rho*lam*Xm
    B=U-p*U0+(1-rho)*lam*W
    cross_sq=rho*(1-rho)*lam**2*V**2
    return A,B,cross_sq,A*B-cross_sq
def main():
    rng=random.Random(2912297);out=[];direct_count=0
    for N,k in [(2,2),(3,3),(4,4),(5,5),(6,6),(2,1),(4,2),(6,3)]:
        U=[[F(rng.randrange(-3,4)) for _ in range(k)] for _ in range(k)]
        S=add([[F(i==j)*F(1,7) for j in range(k)] for i in range(k)],
              [[sum(x*y for x,y in zip(U[i],U[j])) for j in range(k)] for i in range(k)])
        L=[[F(rng.randrange(-3,4),3) for _ in range(k)] for _ in range(k-1)]
        V0=[[sum(x[i]*x[j] for x in L) for j in range(k)] for i in range(k)]
        eta=[F(rng.randrange(-6,7),2) for _ in range(k)]
        w=[F(rng.randrange(-6,7),2) for _ in range(k)]
        pol=rank_polys(S,V0,eta,w)
        for R,T in [(F(3,5),F(4,5)),(F(12,13),F(5,13)),(F(20,29),F(21,29))]:
            rho=R*R
            xi=[R*x+T*y for x,y in zip(eta,w)]
            C0=add(S,outer(xi,xi)); B0=add(add(add(S,V0),outer(w,w)),outer(eta,eta))
            C=[C0[i]+[R*xi[i]] for i in range(k)]+[[R*x for x in xi]+[rho]]
            B=[B0[i]+[eta[i]] for i in range(k)]+[eta+[F(1)]]
            K=add(B,scale(-1,C))
            for a in [F(1,100),F(2,7),F(1),F(7,5),F(11,3),F(10)]:
                for h in [1,2,7,15]:
                    m=sumformula(N,k,a,h,pol,rho,True)
                    if N<=3 and h<=7:
                        assert m==series_moment(N,k,a,h,C,K)-series_moment(N,k,F(0),h,C,K)
                        direct_count+=1
                    out.append((N,k,str(a),h,str(rho),str(m)))
            for a in [F(1),F(2),F(5),F(15)]:
                for h in [F(1,10),F(2,3),F(7,2),F(101,3)]:
                    m=sumformula(N,k,a,h,pol,rho,False)
                    out.append((N,k,str(a),str(h),str(rho),str(m)))
    # Exact counterexample to imposing p=1 on last coefficient.
    N=2;a=F(1,100);h=30;rho=F(999,1000)
    bad=last_matrix(N,a,h,rho,F(1));good=last_matrix(N,a,h,rho,1/(1+a))
    assert bad[-1]<0 and good[-1]>0 and min(good[:2])>0
    mbad=(bad[0]*bad[1]-bad[2])/(bad[0]*bad[1]+bad[2]);mgood=good[-1]/(good[0]*good[1]+good[2])
    print("same coefficients, p=1 relative determinant",float(mbad),"p=1/(1+a)",float(mgood))
    print("full arbitrary power checks",len(out),"independent Taylor moment identities",direct_count)
    Path("verify_full_unit_target.json").write_text(json.dumps(dict(
        exact_replays=len(out),direct_series=direct_count,details=out,
        full_covariance_scalar_guard={"N":N,"alpha":str(a),"h":h,"rho":str(rho),
                                      "p1_relative_det":str(mbad),"correct_p_relative_det":str(mgood)}),indent=1))
if __name__=='__main__':main()
