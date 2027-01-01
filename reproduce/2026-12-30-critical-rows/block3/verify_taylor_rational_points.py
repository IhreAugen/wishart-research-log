"""Independent rational evaluation of the entire transformed determinant polynomial.
Formal z is arbitrary rational here (not necessarily exp(-x)); validates
the algebraic monomial substitution, separate from the sign certificate."""
from fractions import Fraction as F
from math import factorial,comb
from pathlib import Path
import json
import verify_taylor_remainders as V

def original_value(m,b,q,x,z):
    t=(1-b)/2;a=t/b;g=x/(q-1);Z=(q*q-1)/(2*t)
    mu={-1:1/g,0:F(1)};dmu={-1:-1/(g*g),0:F(0)}
    for j in range(m):
        mu[j+1]=(2*j+1)*mu[j]+g*g*mu[j-1]
        dmu[j+1]=(2*j+1)*dmu[j]+2*g*mu[j-1]+g*g*dmu[j-1]
    acc=[F(0)]*4
    for j in range(m+1):
        coeff=[F(2**(j-i)*factorial(j)*comb(j,i),factorial(i)) for i in range(j+1)]
        deriv=[(i+1)*coeff[i+1] for i in range(j)]
        deriv2=[(i+1)*deriv[i+1] for i in range(j-1)]
        def avg(c,shift=0,prime=False):
            return sum(v*Z**i*(dmu if prime else mu)[i+shift] for i,v in enumerate(c))
        def gd(c):return 2*avg(c)+g*avg(c,prime=True) # derivative g^2 / g
        G=[v+(2*deriv[i] if i<len(deriv) else 0) for i,v in enumerate(coeff)]
        D=avg(G,prime=True)+2*g*avg(G,-1)+g*g*avg(G,-1,prime=True)
        row=[gd(coeff),gd(deriv),gd(deriv2),D]
        f=(-a)**j/factorial(j)
        for i in range(4):acc[i]+=f*row[i]
    e0=b*z/q
    ae=(2-x)*e0
    exp=[ae,-t*ae,t*t*ae,b*e0*(1-x*q)]
    A,B,C,D=[(-1)**(m+1)*(e-p) for e,p in zip(exp,acc)]
    return A*D+4*g*Z*(A*C-B*B)
def main():
    fixtures=[(F(2,3),F(3,2),F(1,3),F(4,5)),(F(9,10),F(11,10),F(2,7),F(5,8))]
    out=[]
    for m in range(1,9):
        num,den=V.numerator(m)
        hits=[]
        for b,q,x,z in fixtures:
            values={V.b:b,V.q:q,V.x:x,V.z:z}
            r=F(str(num.subs(values)/den.subs(values)))
            d=original_value(m,b,q,x,z)
            assert r==d,(m,r,d)
            hits.append(str(r))
        out.append({'m':m,'exact_matches':len(hits),'values':hits})
    Path(__file__).with_suffix(".json").write_text(json.dumps(out,indent=2)+"\n")
    print('exact independent rational substitutions',sum(x["exact_matches"] for x in out))
if __name__=='__main__':main()
