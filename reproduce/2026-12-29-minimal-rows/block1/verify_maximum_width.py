"""Exact local Schur complement / log-Laplacian checks for spare row theorem.
Requires sympy; numerical row mean comparisons not used as proof."""
import sympy as s, random,json
from fractions import Fraction
rng=random.Random(2912293)
records=[]
for d in range(1,6):
    k=d+1
    for case in range(10):
        H=s.Matrix(d,d,lambda i,j:rng.randrange(-3,4))
        M=H.T*H+s.eye(d)
        G=s.Matrix(k,d,lambda i,j:rng.randrange(-3,4))
        y=G[:,0];Z=G[:,1:]
        if d>1:
            D=M[1:,1:]+Z.T*Z
            P=s.eye(k)-Z*D.inv()*Z.T
            linear=Z*D.inv()*M[1:,0]
            constant=M[0,0]-(M[0,1:]*D.inv()*M[1:,0])[0]
            q1=(y.T*P*y)[0]-2*(linear.T*y)[0]+constant
            Ddet=D.det()
        else:
            P=s.eye(k);linear=s.zeros(k,1);constant=M[0,0];q1=(y.T*y)[0]+constant;Ddet=1
        assert q1*Ddet==(M+G.T*G).det()
        y0=P.inv()*linear; b=constant-(linear.T*y0)[0]
        assert b>0 and q1==b+((y-y0).T*P*(y-y0))[0]
        assert s.trace(P)>=2
        grad=2*P*(y-y0)
        lap_num=2*s.trace(P)*q1-(grad.T*grad)[0]
        assert lap_num>=0
        records.append(dict(width=d,rows=k,trace=str(s.trace(P)),log_lap=str(lap_num/q1**2)))
# Exact failure with one fewer row:
P=s.diag(1,s.Rational(1,2));y=s.Matrix([2,0]);q=1+(y.T*P*y)[0]
bad=2*s.trace(P)/q-4*(y.T*P*P*y)[0]/q**2
assert bad==-s.Rational(1,25)
# Direct check of the fixed-offset complex wide-target log radial failure.
tau=s.symbols("tau",nonnegative=True);L=s.Integer(2)
test=1+2*tau+2*L**2+(tau-L**2)**2
assert s.diff(test,tau).subs(tau,0)==-6
print(len(records),"exact Schur and log-Laplacian identities; one-row-short violation",bad)
with open("verify_maximum_width.json","w") as f:json.dump(dict(fixtures=records,short_dimension_log_lap=str(bad),wide_target_radial_derivative="-6"),f,indent=2)
