"""Symbolic checks for fixed-loading-ray reduction; requires SymPy."""
import sympy as s
h,t,z,a,b,c=s.symbols("h t z a b c", positive=True)
w=[s.rf(s.Rational(3,2)+h,j)/s.rf(s.Rational(3,2),j)-1 for j in range(1,5)]
r3=s.Rational(5,7)*(1-t/2+15*t*t/4)
r4=s.Rational(25,63)+s.Rational(25,1008)*(56*t*t+240*t*t*t)
assert s.cancel(w[0]*w[2]/w[1]**2-r3.subs(t,1/(h+4)))==0
assert s.cancel(w[0]**2*w[3]/w[1]**3-r4.subs(t,1/(h+4)))==0
Z=s.Rational(9,10)*b/c*(1-15*t)/(t*(7+45*t))
assert s.factor((b*s.diff(r3,t)+c*z*s.diff(r4,t)).subs(z,Z))==0
poly=s.cancel((a-Z**2*(b*r3+2*c*Z*r4))*(t*(7+45*t))**3)
assert s.Poly(poly,t).degree()==6
assert r3.subs(t,s.Rational(1,15))==s.Rational(59,84)
assert r4.subs(t,0)==s.Rational(25,63)
coefs=[s.Rational(1,5),s.Rational(-27,400),s.Rational(1,125),s.Rational(1,625000)]
assert sum(x.subs(h,11)*y for x,y in zip(w,coefs))==s.Rational(-17699,937500)
assert s.Rational(27,16)**2<min(3,s.Rational(20,7))
print("degree 6, exact ratio identities, factor-domain bounds, and negative control verified")
