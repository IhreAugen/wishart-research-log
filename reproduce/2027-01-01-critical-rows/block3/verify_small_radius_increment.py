"""Independent exact noncentral increment and fractional mean-absorption replays.
Uses N=2 exact raw Gaussian expansion and N=3,4 fractional random Sobol replays;
checks equality/continuity and c^2 scaling, not the compactness proof itself."""
from pathlib import Path
import json,math,functools
import numpy as np
import sympy as sp
from scipy.stats import qmc,norm
from scipy.special import hyp1f1
rng=np.random.default_rng(20270105)
# N=2,E one column,Z last independent, C one scalar column,
# arbitrary (including exactly shared) residual cross, polynomial in signed t.
t=sp.symbols('t');g,h,z,w,r,s=sp.symbols('g h z w r s');var=(g,h,z,w,r,s)
@functools.lru_cache(None)
def moment(m):
 if any(j%2 for j in m):return sp.Integer(0)
 return sp.prod(sp.factorial2(j-1) if j else 1 for j in m)
def avg(P):
 return sp.expand(sum(c*moment(mon) for mon,c in sp.Poly(sp.expand(P),*var).terms()))
exact=[]
for rho,sigma in [(sp.Rational(3,5),sp.Rational(4,5)),(sp.Integer(1),sp.Integer(0)),(sp.Integer(0),sp.Integer(1))]:
 for p in [1,2,3]:
  u,c,v=map(int,rng.integers(-3,4,3));c=c or 2;q=int(rng.integers(1,3));a=g+t*u
  d0=a*a+h*h;C=(rho*g+sigma*r+t*v)**2+(rho*h+sigma*s)**2
  det=a*w-h*(z+t*c);det0=a*w-h*z
  raw=avg((det**(2*p)-det0**(2*p))*C**q)
  # Alternate algebra: c_p=E U^(2p); L D_A=h^2; expected inactive increment
  conditional=sum(sp.binomial(2*p,2*j)*sp.factorial2(2*p-2*j-1)*d0**(p-j)*(c*t*h)**(2*j) for j in range(1,p+1))
  assert sp.expand(raw-avg(conditional*C**q))==0
  # Mean-absorbed density derivative at t=0: x coefficient independent of u/v.
  # A is now centered; h_p'(0)=p and c_p=(2p-1)!!.
  C0=(rho*g+sigma*r)**2+(rho*h+sigma*s)**2
  lead=sp.factorial2(2*p-1)*p*c*c*avg((g*g+h*h)**(p-1)*h*h*C0**q)
  assert sp.Poly(raw,t).coeff_monomial(t*t)==lead and lead>0
  assert all(mon[0]%2==0 for mon,co in sp.Poly(raw,t).terms())
  exact.append(dict(p=p,q=q,u=u,v=v,c=c,rho=str(rho),polynomial=str(raw),leading=str(lead)))
print('exact raw-vs-inactive and absorbed leading response identities:',len(exact),flush=True)

# Fractional mean absorption, including singular residual K, with same underlying
# Gaussian draws. L computed by actual projection via batch reduced QR.
def draws(N,ell,seed,power):
 a=norm.ppf(qmc.Sobol(d=N*(N-1+ell),scramble=True,seed=seed).random_base2(power)).reshape(-1,N,N-1+ell)
 return a[:,:,:N-1],a[:,:,N-1:]
def detgram(Z):
 _,RR=np.linalg.qr(Z,mode='reduced');return np.prod(np.square(np.diagonal(RR,axis1=-2,axis2=-1)),axis=-1)
def wide(A,p):
 Q,R=np.linalg.qr(A,mode='reduced');D=np.prod(np.square(np.diagonal(R,axis1=-2,axis2=-1)),axis=-1)
 L=np.clip(1-np.sum(Q[:,0,:]**2,axis=-1),0,1)
 return D**p,L

def test(N,ell,p,q,R,u,v,c,A,W,tt):
 F=A@R+W;D,L=wide(A,p);d=v-R.T@u;score=A[:,0,:]@u
 def absorbed(t):
  S=F.copy();S[:,0,:]+=t*d;G=detgram(S)**q*np.exp(t*score-.5*t*t*(u@u));z=c*c*t*t*L
  # Direct subtraction h-1 loses relative precision at tiny z; use analytic series.
  delta=hyp1f1(-p,.5,-z/2)-1;small=z<1e-6;delta[small]=p*z[small]+p*(p-1)*z[small]**2/6+p*(p-1)*(p-2)*z[small]**3/90
  return D,L,G,delta,z
 def direct(t):
  Ap=A.copy();Ap[:,0,:]+=t*u;Cp=F.copy();Cp[:,0,:]+=t*v;D1,L1=wide(Ap,p);z=c*c*t*t*L1
  delta=hyp1f1(-p,.5,-z/2)-1;small=z<1e-6;delta[small]=p*z[small]+p*(p-1)*z[small]**2/6+p*(p-1)*(p-2)*z[small]**3/90
  return np.mean(D1*delta*detgram(Cp)**q)
 out=[]
 lim=p*np.mean(D*L*detgram(F)**q)
 for t in tt:
  _,_,G,H,z=absorbed(t);x=t*t;de=np.mean(D*H*G);di=direct(t)
  # Independently approximate product derivative split with a centered finite
  # difference in G only; exact h' first derivative with 1F1.
  e=min(t*1e-3,1e-5);Gp=absorbed(t+e)[2];Gm=absorbed(t-e)[2]
  first=c*c*np.mean(D*L*p*hyp1f1(1-p,1.5,-z/2)*G)
  second=np.mean(D*H*(Gp-Gm)/(2*e))/(2*t)
  fd=(np.mean(D*absorbed(t+e)[3]*Gp)-np.mean(D*absorbed(t-e)[3]*Gm))/((t+e)**2-(t-e)**2)
  out.append(dict(t=t,absorbed=float(de),direct=float(di),scaled_first=float(first/(c*c)),scaled_second=float(second/(c*c)),scaled_derivative=float((first+second)/(c*c)),scaled_finite_difference=float(fd/(c*c)),limit=float(lim)))
 return out
num=[]
for i,(N,ell,p,q) in enumerate([(3,2,.13,.17),(3,2,.49,.37),(4,3,.21,1.3),(3,2,.5,.025)]):
 for rho in [0.,.99,1.]:
  R=np.zeros((N-1,ell));R[:ell,:]=rho*np.eye(ell)
  u=np.ones(N-1)/np.sqrt(N-1);v=-p*u[:ell]/q;normload=np.sqrt(u@u+v@v+.5);u/=normload;v/=normload
  A,W0=draws(N,ell,30051+i,16);W=W0*np.sqrt(1-rho*rho)
  for c in [.3,1e-3]:
   re=test(N,ell,p,q,R,u,v,c,A,W,[1e-1,1e-2,1e-3]);num.append(dict(N=N,ell=ell,p=p,q=q,rho=rho,c=c,rows=re))
   z=re[-1];print(N,p,q,rho,c,'scaled derivative',z['scaled_derivative'],'lim',z['limit'],'split/fd diff',abs(z['scaled_derivative']-z['scaled_finite_difference']),flush=True)
   assert z['scaled_derivative']>0
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(exact=exact,numerical=num),indent=2)+'\n')
