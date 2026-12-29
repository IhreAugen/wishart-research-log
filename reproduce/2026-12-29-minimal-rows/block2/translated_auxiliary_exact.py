"""Explicit translated-single-auxiliary N=3 example (four scalar targets).
Exact via independent chi-square and shifted Gaussian moments."""
from fractions import Fraction as F
import math,json
def moments(b,L,eps=F(0),duplicate=True):
    B=2*b/L;u=L-B
    # weight (X+(g+u)^2+3eps)^b for unit replication. Expand in 3eps via degree.
    MAX=2*b+4; M=[F(1),u]
    for j in range(2,MAX+1):M.append(u*M[-1]+(j-1)*M[-2])
    def W(k,p):
        # E[(g+u)^k (g-B)^(2p)], g-B=g+u-L
        return sum(math.comb(2*p,j)*(-L)**(2*p-j)*M[k+j] for j in range(2*p+1))
    def X(j):return 2**j*math.factorial(j)
    # E weight times X,W,XW,W²
    d=F(0);ex=F(0);ew=F(0);etw=F(0)
    shift=3*eps
    for l in range(b+1):
        facl=math.comb(b,l)*shift**(b-l) if duplicate else math.comb(b,l)*math.prod(F(3,2)+l+j for j in range(b-l))*(2*eps)**(b-l)
        if facl==0:continue
        for j in range(l+1):
            m=2*(l-j);coeff=facl*math.comb(l,j)
            d+=coeff*X(j)*M[m]
            ex+=coeff*X(j+1)*M[m];ew+=coeff*X(j)*W(m,1)
            etw+=coeff*(X(j+1)*W(m,1)+X(j)*W(m,2))
    return ex/d,ew/d,etw/d,d
def diff(b,L,ell,eps,s0,s1,duplicate=True):
    X,W,TW,n=moments(b,L,eps,duplicate);T=X+W+3*eps
    TTW=TW+3*eps*(X+2*W)+(3*eps)**2
    aa=ell*(ell*ell+ell*(F(5,2)*T-4*X)+F(3,2)*TTW)
    bb=ell**3/2+F(9,16)*ell**2*T;cc=ell**3/16
    return (s1-s0)*aa+(s1*s1-s0*s0)*bb+(s1**3-s0**3)*cc
def main():
    first=None
    for L0 in range(2,31):
        L=F(L0)
        for b in range(1,L0*L0//2): # positive mean u
            X,W,TW,n=moments(b,L)
            t=F(3,2)*X-F(5,2)*W
            if t>0 and t*t>6*TW:
                first=dict(L=L0,b=b,spot_ell=str(t/2),disc=str(t*t-6*TW),moments=list(map(str,(X,W,TW))))
                print("first exact singular result",first,flush=True);break
        if first:break
    if first is None:return
    L=F(first["L"]);b=first["b"];spot=F(first["spot_ell"])
    a=round(math.sqrt(float(spot))*10);ell=F(a,10)**2
    vals=[]
    for eps in [F(0),F(1,1000),F(1,100),F(1,20)]:
        gap=diff(b,L,ell,eps,F(1,400),F(1,100))
        vals.append({"eps":str(eps),"ell":str(ell),"difference":str(gap),"approx":float(gap)})
        print(eps,ell,float(gap),flush=True)
    # Better finite fixture with simple rational means and strictly negative comparison.
    fixed=[]
    for dup in [False,True]:
        for eps in [F(0),F(1,1000),F(1,100)]:
            gap=diff(40,F(10),F(144,25),eps,F(1,400),F(1,100),dup)
            assert gap<0
            fixed.append(dict(N=3,b=40,L=10,ell="144/25",duplicate=dup,eps=str(eps),difference=str(gap),approx=float(gap)))
            print("fixed",dup,eps,float(gap),flush=True)
    with open('translated_auxiliary_exact.json','w') as f:json.dump(dict(first=first,values=vals,fixed=fixed),f,indent=2)
if __name__=="__main__":main()
