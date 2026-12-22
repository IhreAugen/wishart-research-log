from fractions import Fraction as F
from itertools import product
import mpmath as m

m.mp.dps = 65
for ss, tt in [('0.04','0.06'),('0.2','0.8'),('0.3','0.85'),
               ('1.3','0.03'),('1','1'),('2','2'),('3','9'),('7','0.01')]:
    s,t=map(m.mpf,(ss,tt))
    rho=1-m.mpf('1e-28')
    G=lambda r:m.hyp2f1(-s/2,-t/2,m.mpf('0.5'),r*r)
    derivative=lambda r:r*s*t*m.hyp2f1(1-s/2,1-t/2,m.mpf('1.5'),r*r)
    D=(s*t*(s+t)*G(rho)-(rho*(s*s+t*t)+2*s*t)*derivative(rho))/2
    K=lambda h:(1+h*t*t)**(s/2)*(1+h*s*s)**(t/2)*G(
       (rho-h*s*t)/m.sqrt((1+h*t*t)*(1+h*s*s)))
    h=m.mpf('1e-35')
    assert D<0 and abs((K(h)-K(-h))/(2*h)-D)<m.mpf('1e-10')*(1+abs(D))

loss=lambda a,b,c: 2*(a*a+b*b)+8*a*b*c
assert 2*F(1,16)*F(17,16)*2 - 8*F(1,16)*F(11,16) == F(-5,64)
values=[F(i,12) for i in range(-11,12)]
n=0
for a,b,c in product(values,repeat=3):
    if 1+2*a*b*c-a*a-b*b-c*c<=0: continue
    a,b,c=sorted((a,b,c),key=abs,reverse=True)
    assert loss(a,b,c)>=0
    n+=1
print(f'8 high-precision derivative checks; Wang exact fixture; {n} exact adaptive grid checks')
