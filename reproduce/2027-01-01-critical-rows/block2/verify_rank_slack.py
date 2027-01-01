"""Exact rank-reduction geometry and high-precision independent checks of the
all-real-power logarithmic subharmonicity theorem. No sampled signs as proof."""
from pathlib import Path
import json
import sympy as s
import numpy as np
import mpmath as mp
from itertools import product
rng=np.random.default_rng(20270102)
geo=[]
for N in range(2,8):
 for d in range(1,N):
  for trial in range(3):
   while True:
    E=s.Matrix(rng.integers(-3,4,size=(N,d)).tolist())
    if E.rank()==d:break
   u=s.Matrix(rng.integers(-3,4,size=(d,1)).tolist());y=s.Matrix(rng.integers(-3,4,size=(N,1)).tolist())
   Gram=E.T*E;D0=Gram.det();P=s.eye(N)-E*Gram.inv()*E.T;w2=(y.T*P*y)[0]
   m=E*Gram.inv()*u;h=m.dot(m);A=E+y*u.T
   D=(A.T*A).det();assert D==D0*((1+m.dot(y))**2+h*w2)
   # Gram determinant of appended y, exactly invariant (even if A singular).
   G=A.row_join(y);assert (G.T*G).det()==D0*w2
   if D!=0:
    Pa=s.eye(N)-A*(A.T*A).inv()*A.T
    assert s.expand(D*(y.T*Pa*y)[0])==D0*w2
   geo.append([N,d,trial,str(D0),str(D),str(w2)])
print('Independent rank-slack exact geometry:',len(geo),'cases',flush=True)
# Exact Laplacian of squared directional cosine in an arbitrary dimension from
# explicit Cartesian differentiation. Check arbitrary F(lambda) coefficients.
for D in range(1,8):
 xs=s.symbols('x:'+str(D+1));b=xs[0];S=sum(x*x for x in xs);L=b*b/S
 assert s.cancel(S*sum(s.diff(L,x)**2 for x in xs)-4*L*(1-L))==0
 assert s.cancel(S*sum(s.diff(L,x,2) for x in xs)-(2-2*(D+1)*L))==0
q,D,L,z,H=s.symbols('r D lambda z H')
# H=h'/h; replace h''/h by the hypergeometric ODE, then H= kappa/(2z).
k=s.symbols('kappa');mu2=z/(1-L)
expr=q*(D-1)+4*L*(1-L)*mu2**2*((q/2-(D+z)*H)/(2*z)-H**2)+(2-2*(D+1)*L)*(-mu2*H)
assert s.cancel(expr.subs(H,k/(2*z))-(q*(D-1)-k+L/(1-L)*(q*z-z*k-k*k)))==0
K=s.symbols('K');ref=q*(D-2+K)+q*L/(1-L)*(z*K-q*(1-K)**2)
assert s.cancel(expr.subs(H,q*(1-K)/(2*z))-ref)==0
print('Exact differential identities passed (dimensions 2–8 and arbitrary parameters)',flush=True)
# No scipy differentiation: compare exact hypergeometric moment evaluations and
# mp.diff in Cartesian/radial coordinates, independent of spherical ODE formula.
mp.mp.dps=50

def m(D,r,b,t,mu):
 S=b*b+t*t;nu=mp.mpf(D)/2
 return (2*S)**(r/2)*mp.gamma(nu+r/2)/mp.gamma(nu)*mp.hyp1f1(-r/2,nu,-mu*mu*t*t/(2*S))
res=[];worst=mp.mpf(0);min_gap=mp.inf;min_cs=mp.inf;maxK=mp.mpf(0)
for D,r_,b_,t_,mu_ in product([2,3,5],['.01','.1','.9','1','2.3','6.5'],['0','.4','1.9'],['.05','.7','4'],['0','.7','8','50']):
 r,b,t,mu=map(mp.mpf,(r_,b_,t_,mu_));S=b*b+t*t;z=mu*mu*t*t/S;lam=b*b/S
 J=m(D,r,b,t,mu);M=m(D,r-2,b,t,mu);K=(D+r-2)*S*M/J
 log=lambda x,y:mp.log(m(D,r,x,y,mu))
 lap=S*(mp.diff(lambda x:log(x,t),b,2)+mp.diff(lambda y:log(b,y),t,2)+(D-1)/t*mp.diff(lambda y:log(b,y),t))
 cs=z*K-(D+r-2)*(1-K)**2
 dg=r*(D-2+K)+r*lam/(1-lam)*(z*K-r*(1-K)**2)
 err=abs(lap-dg)/max(1,abs(lap),abs(dg));worst=max(worst,err)
 assert err<mp.mpf('1e-40'),(D,r,b,t,mu,lap,dg)
 assert cs>=-mp.mpf('1e-40') and lap>0 and K>0 and K<=1+mp.mpf('1e-40')
 min_gap=min(min_gap,lap);min_cs=min(min_cs,cs);maxK=max(maxK,K)
 res.append([D,r_,b_,t_,mu_,mp.nstr(K,12),mp.nstr(cs,12),mp.nstr(lap,12)])
# Endpoint t=0: h'(0)=p/D independently, log J lap at t=0 is r(D-1)+r mu².
end=[]
for D,r_,b_,mu_ in product([2,3,5],['.01','.9','1.9'],['.3','2'],['0','1','50']):
 r,b,mu=map(mp.mpf,(r_,b_,mu_));f=lambda x,y:mp.log(m(D,r,x,y,mu))
 # at t=0 radial D-direction second derivative = D times one Cartesian second derivative
 lap=b*b*(mp.diff(lambda x:f(x,0),b,2)+D*mp.diff(lambda y:f(b,y),0,2))
 target=r*(D-1)+r*mu*mu
 err=abs(lap-target)/max(1,abs(target));assert err<mp.mpf('1e-41')
 end.append([D,r_,b_,mu_,mp.nstr(lap,12)])
print('Independent fractional moment differential checks:',len(res),'+ endpoints',len(end),'worst',mp.nstr(worst,5),'min positive gap',mp.nstr(min_gap,8),flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(geometry=geo,cartesian_dimensions=7,algebra='exact',differential_checks=res,endpoints=end,worst_relative_error=str(worst),min_gap=str(min_gap),min_CS=str(min_cs),max_K=str(maxK)),indent=2)+'\n')
