"""A strictly SPD counterexample only to incremental coefficient positivity,
and exact count-sign evidence after correct regrouping."""
from audit_adjacent_square import M
from math import prod
from pathlib import Path
import sympy as s,json
q=s.Integer(5);r=s.Rational(9,10);a=b=r*r;W=s.Matrix([1,a+b,a*b]);L=s.Matrix([1,1+b,b])
u=-s.Rational(5,2);a0=s.Rational(1,100)
U=s.Matrix([u*u+1,b*(u*u+1)+2*r*u,2*r*b*u]);V=s.Matrix([u*u,u*u*(1+b),u*u*b]);m=M(q)
F=lambda x,y:(x.T*m*y)[0]
d=[2*a0*F(W,W),2*a0*(F(U,W)+F(W,L))+a0*a0*F(W,W),2*a0*(F(V,W)+F(U,L))+2*a0*a0*F(W,L),2*a0*F(V,L)+a0*a0*F(L,L)]
assert d[1]<0
n=s.symbols('n');h=q-s.Rational(1,2);gamma=q-2;D=prod(h+1+j for j in range(3));T=[h*D]+[prod(n-j for j in range(i))*prod(h+1+j for j in range(i-1,3)) for i in range(1,5)]
Z=[(gamma+j)*T[j]+j*T[j-1] for j in range(1,5)]
pol=s.Poly(s.expand(sum(x*y for x,y in zip(Z,d))),n)
# Exact expansion in (n-1) for all count n>=1.
poly=s.Poly(pol.as_expr().subs(n,n+1),n);assert all(c>0 for c in poly.all_coeffs())
out=dict(q=5,rho=['9/10','9/10'],u=['-5/2','0','1/10'],v=['1','0'],normalized_increment_coeff=list(map(str,d)),regrouped_shifted_count_poly=str(poly.as_expr()),description="Negative d2 in exact SPD example; all actual derivative count coefficients strictly positive.")
Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
print(out)
