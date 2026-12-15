import sympy as s
x1,x2,y1,y2,g1,g2=s.symbols('x1 x2 y1 y2 g1 g2')
r,a,b,c=s.symbols('r a b c',real=True)
rho,eta=s.Rational(3,5),s.Rational(4,5)
U=s.Matrix([x1+a*r,x2])
V=s.Matrix([rho*x1+eta*y1+b*r,rho*x2+eta*y2])
G=s.Matrix([g1+c*r,g2])
def expectation(f):
    out=0
    for powers,coef in s.Poly(f,x1,x2,y1,y2,g1,g2).terms():
        if any(i%2 for i in powers): continue
        out+=coef*s.prod(s.factorial2(i-1) for i in powers if i)
    return s.expand(out)
full=expectation(s.Matrix.hstack(U,G).det()**2*V.dot(V))
red=expectation(U.dot(U)*V.dot(V))
increment=s.expand(c*c*r*r*(2+2*rho*rho+b*b*r*r))
assert s.expand(full-red-increment)==0
# Exact test: correlated directions oppose each other, independent loading survives.
fixture=s.expand(full.subs({a:1,b:-1,c:s.Rational(2,3)}))
assert fixture.coeff(r,2)>0 and fixture.coeff(r,0)==4+4*rho*rho
print('exact full-minus-reduced:',increment)
print('opposing-load fixture:',fixture)
