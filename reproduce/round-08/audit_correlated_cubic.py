"""Independent exact audit of the round-8 correlated cubic obstruction.

Run: python wishart_round8/audit_correlated_cubic.py
Finite identities support an analytic continuity argument; they are not
proof-assistant verification and do not prove global 5/4 sufficiency.
"""
import json
import sympy as s

checks = {}


def check(name, expression):
    checks[name] = s.simplify(expression) == 0
    assert checks[name], (name, expression)


x, U, p, c = s.symbols("x U p c", real=True)
w = 1 - U
S = s.Matrix([[5, 1], [1, 1]])
v = s.Matrix([2, 0])
Sigma = s.Matrix([[5, 1, 2], [1, 1, 0], [2, 0, 2]])
check("rho_exactly_one", (v.T * S.inv() * v)[0] - 1)
checks["full_scale_positive_definite"] = [
    Sigma[:j, :j].det() for j in range(1, 4)
] == [5, 4, 4]
assert checks["full_scale_positive_definite"]

q0, a0, U0 = s.Rational(1, 1000), s.Integer(2), s.Rational(1, 5)
B0 = 1 - U0
F = lambda z: 1 + q0 * z / a0
m = (1 + B0 * x) ** q0 * F(U0 / (1 + B0 * x)) / F(U0)
d1, d2, d3 = [s.diff(m, x, j).subs(x, 0) for j in (1, 2, 3)]
check("exact_first_derivative", d1 - s.Rational(9001, 12501250))
check("exact_second_derivative", d2 + s.Rational(7992999, 15626562500))
check("exact_third_derivative", d3 - s.Rational(13981004001, 19533203125000))
check("negative_9_over_8_certificate", d3 + 3*d2 + s.Rational(9, 8)*d1
      + s.Rational(341343873, 39066406250000))
check("positive_actual_cubic_bracket", d3 + 24*d2 + 144*d1
      - s.Rational(1799416034001, 19533203125000))

# For positive integer p the terminating hypergeometric polynomial gives
# the q-linear coefficient G. Check its derivative by the binomial theorem.
q = s.symbols("q")
for n in range(1, 9):
    Fn = sum(s.rf(-q, j)*s.rf(-n, j)*U**j/(s.factorial(j)**2)
             for j in range(n + 1))
    Gn = s.diff(Fn, q).subs(q, 0)
    check(f"terminating_G_derivative_p_{n}",
          U*s.diff(Gn, U) - (1 - (1-U)**n))

# Independently differentiate g'(x); only log derivatives are needed.
g1 = w ** (p+1)
g2_over_g1 = p - (p+1)*w
g3_over_g1 = g2_over_g1**2 - p + (p+1)*w**2
c_needed = 1 + (p+1)*U - (p+1)*(p+2)*U**2
check("boundary_required_coefficient", -g3_over_g1 - 3*g2_over_g1 - c_needed)
check("boundary_square_certificate", s.Rational(5, 4)-c_needed
      - ((p+1)*(p+2)*(U-1/(2*(p+2)))**2 + 1/(4*(p+2))))
check("boundary_optimal_U", s.diff(c_needed, U).subs(U, 1/(2*(p+2))))
check("boundary_optimal_value", c_needed.subs(U, 1/(2*(p+2)))
      - (1+(p+1)/(4*(p+2))))
check("boundary_supremum", s.limit(1+(p+1)/(4*(p+2)), p, s.oo) - s.Rational(5, 4))

# Optional, independently generated p=2 counterexample.
q2, a2, U2 = s.Rational(1, 100), s.Rational(11, 10), s.Rational(1, 8)
F2 = lambda z: 1 + 2*q2*z/a2 + q2*(q2-1)*z*z/(a2*(a2+1))
m2 = (1+(1-U2)*x)**q2 * F2(U2/(1+(1-U2)*x))/F2(U2)
e1, e2, e3 = [s.diff(m2, x, j).subs(x, 0) for j in (1, 2, 3)]
check("optional_p2_negative_certificate", e3 + 3*e2 + s.Rational(9, 8)*e1
      + s.Rational(26531658153, 84290048000000))
check("optional_p2_required_coefficient", -(e3+3*e2)/e1
      - s.Rational(26461940967, 22602880000))

print(json.dumps({
    "status": "passed", "sympy_version": s.__version__,
    "exact_checks": len(checks), "checks": checks,
    "scope": "Exact correlated obstruction and necessary uniform coefficient >=5/4; global sufficiency unresolved",
    "formal_verification": False,
}, indent=2))
