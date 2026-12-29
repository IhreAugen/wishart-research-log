"""Symbolic certification of derivative of determinant-value conditional moment
for saturated first and unit target widths two. Finite integer scalar powers only.
Bernstein coefficients on rho in [0,1], ordinary power coefficients in gap x>=0."""
import sympy as s,json
from fractions import Fraction
x,rho,d=s.symbols('x rho d');tau=1-rho
q=[s.Integer(2),x+1,x*x];a=[s.Integer(2),2+d,(2+d)*(1+d)]
def shift(p):return s.expand((x-1)*p-x*s.diff(p,x))
def invert(poly):
    poly=s.Poly(poly,d);out=0;v=s.Integer(1)
    for i in range(poly.degree()+1):out+=poly.nth(i)*v;v=shift(v)
    return s.expand(out)
def moment(h,a,b):return s.expand(2**h*sum(s.binomial(h,j)*s.rf(a,j)*s.rf(b,h-j)*rho**(h-j) for j in range(h+1)))
def bern(p):
    p=s.Poly(s.expand(p),rho);n=int(p.degree()) if not p.is_zero else 0
    coeff=[sum(p.nth(i)*s.binomial(k,i)/s.binomial(n,i) for i in range(k+1)) for k in range(n+1)]
    return coeff

def cert(p):
    out=[]
    for (j,),v in s.Poly(s.expand(p),x).terms():
        # factor powers rho and (1-rho) before checking Bernstein, if present.
        v=s.Poly(v,rho);v0=v.as_expr();m=n=0
        if v0==0:continue
        while v.eval(0)==0:v=v.exquo(s.Poly(rho,rho));m+=1
        while v.eval(1)==0:v=v.exquo(s.Poly(1-rho,rho));n+=1
        b=bern(v.as_expr());out.append((j,m,n,[str(c) for c in b],all(c>=0 for c in b)))
    return out

allout=[];failed=[]
for h in range(0,7):
    X=moment(h,1+d/2,-d/2);Xm=X.subs(d,d-2);U=moment(h,2+d/2,-d/2);V=moment(h,1+d/2,1-d/2);W=moment(h,2+d/2,1-d/2)
    records={}
    for j in range(2):
        da=a[j+1]-a[j];C=s.diff(invert(a[j]*X+rho*da*Xm),x);A=s.diff(invert(a[j]*U+tau*da*W),x);E=s.diff(invert(da*V),x)
        records[f'j{j}']={name:cert(p) for name,p in [('C',C),('A',A),('det',C*A-rho*tau*E**2)]}
    # P_j j=0,1 because scalar loading rank consumes one direction of r=2;
    # W degree zero -> a1 times U. All derivatives should be nonnegative.
    for j in range(2):records[f'P{j}']=cert(s.diff(invert(a[j]*X),x))
    records['W0']=cert(s.diff(invert(a[1]*U),x))
    def nonnegative(v):return all(row[-1] for row in v)
    def positive_inside(v):return nonnegative(v) and any(any(c!='0' for c in row[3]) for row in v)
    # A>0 in the interior and determinant >=0 imply C>=0; requiring every
    # elevation-zero Bernstein coefficient of C to be nonnegative is stronger
    # and not necessary. Retain the failures without mistaking them for a sign counterexample.
    ok=all(positive_inside(records[f'j{j}']['A']) and nonnegative(records[f'j{j}']['det']) for j in range(2)) and all(nonnegative(records[k]) for k in ('P0','P1','W0'))
    strong=all(nonnegative(records[f'j{j}']['C']) for j in range(2))
    print('h',h,'matrix PSD certificate:',ok,'unnecessary C Bernstein test:',strong,flush=True)
    if not ok:failed.append(h)
    allout.append(dict(h=h,passed=ok,strong_C_test=strong,records=records))
assert not failed,failed
with open('gap_derivative_certificate.json','w') as f:json.dump(allout,f,indent=1)
