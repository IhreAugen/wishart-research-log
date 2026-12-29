"""Bounded exact falsification of a stronger gamma-mixture tail certificate
for first tilt exponent one. This is NOT a proof for arbitrary scalar powers."""
from fractions import Fraction as F
import itertools as it,math,json,random
from verify_two_wide_general import coeff,cross
from verify_one_wide import perm_sign
def det(A):
    return sum(perm_sign(p)*math.prod(A[i][j] for i,j in enumerate(p)) for p in it.permutations(range(len(A))))
def md(n,d,C,K):
    k=len(C);return sum(coeff(n,d,k,mask.bit_count())*det([[K[i][j] if mask>>j&1 else C[i][j] for j in range(k)] for i in range(k)]) for mask in range(1<<k))
def mix(n,C,K):
    k=len(C)-1
    B=[[a+b for a,b in zip(x,y)] for x,y in zip(C,K)]
    rho=C[k][k]/B[k][k]
    def evalp(u,d):
        s=(1/u-1)/(2*B[k][k]);v=1/(1+2*C[k][k]*s)
        Cs=[[C[i][j]-2*s*v*C[i][k]*C[j][k] for j in range(k)] for i in range(k)]
        Bs=[[B[i][j]-2*s*u*B[i][k]*B[j][k] for j in range(k)] for i in range(k)]
        Ks=[[Bs[i][j]-Cs[i][j] for j in range(k)] for i in range(k)]
        return (rho+(1-rho)*u)**(d//2)*md(n,d,Cs,Ks)
    # exact interpolate difference using three nonzero nodes.
    pts=[F(1),F(1,2),F(1,3)]
    y=[evalp(u,2)-evalp(u,0) for u in pts]
    co=[F(0)]*3
    for i,u in enumerate(pts):
        v,w=[t for j,t in enumerate(pts) if i!=j]
        den=(u-v)*(u-w)
        for j,z in enumerate([v*w,-v-w,F(1)]):co[j]+=y[i]*z/den
    assert sum(co[i]*F(2,5)**i for i in range(3))==evalp(F(2,5),2)-evalp(F(2,5),0)
    return co

def main():
    rng=random.Random(2912298); bad=[]; best=None; worst=None
    fixtures=[]
    for k in [2,3]:
        # focused strongly opposing cross load, residual covariance nearly rank one;
        # diagonal leading loading norm and rank one cross covariance alignment.
        for eps in [F(1,100),F(1,10),F(1)]:
            for amp in [1,3,8]:
                for sc in [1,3,8]:
                    # K from k first loading rows, A cov K_0=I, scalar loads on first vector.
                    L=[[F(int(i==j)) for j in range(k)]+[F(-sc if i==0 else 0)] for i in range(k)]
                    R=[F(amp if i==0 else 0) for i in range(k)]+[F(sc)]
                    C=[[R[i]*R[j]+eps*int(i==j) for j in range(k+1)] for i in range(k+1)]
                    fixtures.append((k,C,cross(L),"opposing_rank_one"))
    # Arbitrary oriented perturbations, reproducible moderate sample not a proof.
    for j in range(160):
        k=2+j%2
        R=[[F(rng.randrange(-4,5)) for _ in range(k+1)] for _ in range(k+1)]
        C=[[sum(a*b for a,b in zip(R[i],R[j]))+F(1,7)*int(i==j) for j in range(k+1)] for i in range(k+1)]
        L=[[F(rng.randrange(-3,4)) for _ in range(k+1)] for _ in range(k)]
        fixtures.append((k,C,cross(L),"oriented"))
    for k,C,K,tag in fixtures:
        p=mix(k,C,K)
        assert p[2]>=0 and sum(p)>0, (tag,p)
        # Moment difference divided by base gamma moment:
        # g0+g1*(N/2+h)/(N/2)+g2*(N/2+h)(N/2+h+1)/[(N/2)(N/2+1)].
        z=F(k,2)
        a=p[2]/(z*(z+1)); b=p[1]/z+p[2]*(2*z+1)/(z*(z+1));c=sum(p)
        if p[1]+p[2]<0:
            bad.append((k,tag,p,C,K))
        if b<0 and a>0:
            h=-b/(2*a); val=a*h*h+b*h+c
        else: h=F(0);val=c
        if worst is None or val/c<worst[0]:worst=(val/c,k,tag,h,p,C,K)
        assert val>0,(k,p,a,b,c,h,val)
    print(len(fixtures),"exact gamma-mixture polynomial checks; negative cumulative tail",len(bad),flush=True)
    print("smallest minimum relative to h=0",worst[0],"at",worst[3], "coeffs",worst[4],flush=True)
    if bad:
        print("first tail failure",bad[0],flush=True)
    def fmt(obj):
        if isinstance(obj,F):return str(obj)
        if isinstance(obj,(tuple,list)):return [fmt(x) for x in obj]
        return obj
    with open("explore_scalar_power.json","w") as f:json.dump(dict(fixtures=len(fixtures),negative_cumulative_tail=len(bad),first_failure=fmt(bad[0]) if bad else None,worst=fmt(worst)),f,indent=2)
if __name__=="__main__":main()
