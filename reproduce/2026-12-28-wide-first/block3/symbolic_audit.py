"""Independent symbolic audit of the derivative and determinant-tilt coefficient identities.
No numerical sampling; each assertion is an exact polynomial identity."""
import sympy as s
from pathlib import Path
import json
n,d=s.symbols('n d')
c=s.symbols('c11 c22 c33 c12 c13 c23')
k=s.symbols('k11 k22 k33 k12 k13 k23')
def mat(a):return s.Matrix([[a[0],a[3],a[4]],[a[3],a[1],a[5]],[a[4],a[5],a[2]]])
C,K=mat(c),mat(k);B=C+K
sets=((0,1,2),(1,0,2),(2,0,1))
def cyc(A):return A[0,1]*A[1,2]*A[0,2]
mu=[n*B[i,i]+d*K[i,i] for i in range(3)]
F=s.prod(mu)+sum(mu[i]*(2*n*B[j,l]**2+2*d*(B[j,l]**2-C[j,l]**2)) for i,j,l in sets)+8*n*cyc(B)+8*d*(cyc(B)-cyc(C))
poly=s.Poly(s.expand(F),d)
# Derive coefficients directly by algebra, not saved recurrence.
H=s.zeros(3);D0=s.zeros(3);P=s.prod(k[:3]);v=s.Matrix([K[1,2],K[0,2],K[0,1]])
W=v*v.T
for i,j,l in sets:
    H[i,i]=K[j,j]*K[l,l]
    D0[i,i]=n*n*C[j,j]*C[l,l]+2*n*C[j,l]**2
for i,j,l in ((0,1,2),(0,2,1),(1,2,0)):
    H[i,j]=H[j,i]=K[l,l]*K[i,j]
    D0[i,j]=D0[j,i]=2*n*C[i,j]*C[l,l]+4*C[i,l]*C[j,l]
hdiag=sum(C[i,i]*H[i,i] for i in range(3));wdiag=sum(C[i,i]*W[i,i] for i in range(3));ksum=sum(K[i,i]*W[i,i] for i in range(3))
L1=s.trace(K*D0)
L2=4*n*s.trace(C*H)+4*s.trace(C*W)+(2*n*n-4*n)*hdiag+(2*n-4)*wdiag
L3=3*n*n*P+4*n*ksum+8*cyc(K)
coef=[L1+L2+L3,2*s.trace(C*H)+(n-2)*hdiag+3*n*P+2*ksum,P]
for j,e in enumerate(coef,1):
    assert s.expand(poly.nth(j)-e)==0
# Verify degree grouping independently.
z=s.symbols('z');group=s.Poly(s.expand(poly.nth(1).subs({a:z*a for a in k},simultaneous=True)),z)
for j,e in enumerate((L1,L2,L3),1):assert s.expand(group.nth(j)-e)==0
assert s.expand(P+2*cyc(K)-ksum-K.det())==0
# Mean-Gram derivative: noncentral moment expression with independent formal U.
U=K;mu2=[n*C[i,i]+U[i,i] for i in range(3)]
F2=s.prod(mu2)+sum(mu2[i]*(2*n*C[j,l]**2+4*C[j,l]*U[j,l]) for i,j,l in sets)+8*n*cyc(C)+8*(C[0,1]*C[1,2]*U[0,2]+C[0,1]*C[0,2]*U[1,2]+C[0,2]*C[1,2]*U[0,1])
w=s.symbols('w1:4');D=s.zeros(3)
for i,j,l in sets:D[i,i]=mu2[j]*mu2[l]+2*n*C[j,l]**2+4*C[j,l]*U[j,l]
for i,j,l in ((0,1,2),(0,2,1),(1,2,0)):D[i,j]=D[j,i]=2*C[i,j]*mu2[l]+4*C[i,l]*C[j,l]
derivative=sum(s.diff(F2,k[i])*w[i]**2 for i in range(3))+sum(s.diff(F2,k[j])*w[i]*w[l] for j,i,l in ((3,0,1),(4,0,2),(5,1,2)))
assert s.expand(derivative-(s.Matrix(w).T*D*s.Matrix(w))[0])==0
vc=s.Matrix([C[1,2],C[0,2],C[0,1]])
D0corr=2*n*C+4*vc*vc.T+s.diag(*(n*(n-2)+(2*n-4)*y*y for y in vc))
assert all(s.expand(x.subs({c[i]:1 for i in range(3)}))==0 for x in (D0-D0corr))
assert all(s.expand(x.subs({x:0 for x in k}))==0 for x in D-D0)
# Ratio negative control: the actual tilted MGF includes baseline; ratio alone not nonnegative increment.
r=s.Rational(4,5);eps=s.Rational(1,100)
ratio_cross=(2*eps)**2+4*((r-eps)**2-r*r)
assert ratio_cross==-s.Rational(79,1250)
ans=dict(shape_coefficients=3,homogeneous_coefficients=3,det_identity=True,mean_gram_derivative=True,central_gradient_decomposition=True,zero_mean_check=True,ratio_cross=str(ratio_cross))
print(ans)
Path(__file__).with_name('symbolic_audit.json').write_text(json.dumps(ans,indent=2)+'\n')
