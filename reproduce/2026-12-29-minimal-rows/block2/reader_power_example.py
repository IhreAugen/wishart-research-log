import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"block1"))
from fractions import Fraction as F
from verify_one_wide import pprod
from explore_scalar_power import mix
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
    import order_example_exact as ex
R=ex.R; A=ex.A;B=ex.B
DAB=pprod(A,B)
e0=ex.ex(DAB)
e1=ex.ex(pprod(DAB,R))/ex.ex(R)-e0
R2=pprod(R,R);e2=ex.ex(pprod(DAB,R2))/ex.ex(R2)-e0
b=(e2-2*e1)/2;a=e1-b # scalar first normalized covariance = a h+b h²
# for first A tilt at alpha=1, C,K matrices from exact fixture; compare residual target B,R Laplace.
g=mix(2,ex.C1,ex.K)
for h in [F(1,2),F(1),F(5,3),F(4)]:
    sf=a*h+b*h*h
    wf=sum(g[i]*[F(1),1+h,(1+h)*(2+h)/2][i] for i in range(3))*ex.ex(A)
    assert sf<0 and wf>0
    print("h",h,"scalar-first normalized Cov",sf,"wide-first normalized Cov",wf)
