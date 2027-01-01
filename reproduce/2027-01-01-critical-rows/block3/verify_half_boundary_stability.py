"""Independent audit of row-scaling scores and unequal-amplitude limits.
Exact integer-polynomial checks plus fractional Sobol diagnostics. The theorem
uses Gaussian density differentiation and compactness, not these numerical signs.
"""
import json,functools,math
from pathlib import Path
import numpy as np
import sympy as sp
from scipy.stats import norm,qmc
rng=np.random.default_rng(20270104)

# Exact raw Gaussian polynomial N=2,widths(2,1), p=q=1 (no formula for joint Wishart).
a,b=sp.symbols('a b');z=sp.symbols('z0:6')
B=sp.Matrix([[z[0]+a,z[1]],[z[3],z[4]]]);C=sp.Matrix([z[2]+b,z[5]])
D1=sp.expand(B.det()**2);D2=(C.T*C)[0];h=sp.expand(D1*D2)
exact=[]
for case in range(5):
 R=sp.Matrix(rng.integers(-2,3,size=(3,3)).tolist());K=R.T*R+sp.eye(3)
 cov=sp.diag(K,K)
 @functools.lru_cache(None)
 def moment(m):
  if not sum(m):return sp.Integer(1)
  if sum(m)%2:return sp.Integer(0)
  i=next(i for i,x in enumerate(m) if x);u=list(m);u[i]-=1
  s=0
  for j in range(len(m)):
   if u[j] and cov[i,j]:
    v=u.copy();v[j]-=1;s+=u[j]*cov[i,j]*moment(tuple(v))
  return s
 def ex(f):
  return sp.expand(sum(c*moment(m) for m,c in sp.Poly(sp.expand(f),*z).terms()))
 H=ex(h);direct=sp.expand(a*sp.diff(H,a)+b*sp.diff(H,b))
 inv=K.inv();score=inv*sp.Matrix(z[:3]);scB=z[0]*score[0]+z[1]*score[1]-2;scC=z[2]*score[2]-1
 # For B square, lower-rows-only det term zero. For C scalar, lower term z5^2.
 # Density score scaled first residual coordinates, derivative '−score' plus leading 2.
 # The normalized first-row derivative differs by a mean score; exact identity holds
 # even when normalization a^-2,b^-2 introduces Laurent powers.
 score_full=sp.expand(4*H-ex(h*(scB+scC))-2*ex(D1*z[5]**2))
 assert sp.expand(direct-score_full)==0
 # Finite secondary b case.
 alt=sp.expand(2*H-ex(h*scB)+b*ex(h*score[2]));assert sp.expand(direct-alt)==0
 # Limit normalized /a^2 with b fixed.
 leadA=sp.Poly(H,a).coeff_monomial(a*a);leadB=sp.Poly(H,b).coeff_monomial(b*b);leadBoth=sp.Poly(H,a,b).coeff_monomial(a*a*b*b)
 assert leadA==ex(z[4]**2*D2) and leadB==ex(D1) and leadBoth==ex(z[4]**2)
 assert sp.Poly(direct,a).coeff_monomial(a*a)==sp.expand(2*leadA+b*sp.diff(leadA,b))
 assert sp.Poly(direct,a,b).coeff_monomial(a*a*b*b)==4*leadBoth
 exact.append(dict(K=[[int(K[i,j]) for j in range(3)] for i in range(3)],both_lead=str(leadBoth),one_lead=str(leadA)))

# Fractional replays use underlying centered Gaussian draws. Lower-row Gram
# cofactors and determinants computed independently of the first row.
def lower_gram(R):
 n,k=R.shape[1:];G=np.einsum('sri,srj->sij',R,R);D=np.maximum(np.linalg.det(G),0.) if n>=k else np.zeros(len(R));adj=np.empty_like(G)
 for i in range(k):
  for j in range(k):
   rr=[u for u in range(k) if u!=j];cc=[u for u in range(k) if u!=i]
   adj[:,i,j]=((-1)**(i+j))*np.linalg.det(G[:,rr][:,:,cc]) if k>1 else 1.
 return D,adj

def normdet(Q,c,lower,diverge):
 D,adj=lower;row=Q.copy();row[:,0]+=c
 if diverge:
  row/=c;const=D/c**2
 else:const=D
 val=np.maximum(const+np.einsum('si,sij,sj->s',row,adj,row),0.)
 return val,const

def run_case(N,k,ell,p,q,K,case,seed):
 Z=norm.ppf(qmc.Sobol(d=N*(k+ell),scramble=True,seed=seed).random_base2(17))@np.kron(np.eye(N),np.linalg.cholesky(K)).T
 Z=Z.reshape(-1,N,k+ell);first=Z[:,0,:];score=first@np.linalg.inv(K);zB=first[:,:k];zC=first[:,k:];sB=np.einsum('si,si->s',zB,score[:,:k])-k;sC=np.einsum('si,si->s',zC,score[:,k:])-ell
 lowerB=lower_gram(Z[:,1:,:k]);lowerC=lower_gram(Z[:,1:,k:]);MB=np.maximum(lowerB[1][:,0,0],0);MC=np.maximum(lowerC[1][:,0,0],0)
 # cases: all divergent with possibly imbalanced scaling; or one finite (also 0).
 if case=='both':
  divB=divC=True;L=2*(p+q)*np.mean(MB**p*MC**q);pars=[(t,t**.33) for t in [25.,100.,400.,1600.]]
 elif case=='B_only':
  divB=True;divC=False;D,_=normdet(zC,.7,lowerC,False);val=MB**p*D**q;L=np.mean(val*(2*p+.7*score[:,k]));pars=[(t,.7) for t in [5.,25.,100.,400.]]
 elif case=='C_only':
  divB=False;divC=True;D,_=normdet(zB,.5,lowerB,False);val=D**p*MC**q;L=np.mean(val*(2*q+.5*score[:,0]));pars=[(.5,t) for t in [5.,25.,100.,400.]]
 else:
  divB=True;divC=False;D,_=normdet(zC,0.,lowerC,False);L=2*p*np.mean(MB**p*D**q);pars=[(t,0.) for t in [5.,25.,100.,400.]]
 vals=[]
 for a,b in pars:
  D1,const1=normdet(zB,a,lowerB,divB);D2,const2=normdet(zC,b,lowerC,divC);prod=D1**p*D2**q
  term1=2*p-sB-2*p*np.divide(const1,D1,out=np.zeros_like(D1),where=D1>0) if divB else a*score[:,0]
  term2=2*q-sC-2*q*np.divide(const2,D2,out=np.zeros_like(D2),where=D2>0) if divC else b*score[:,k]
  estimate=np.mean(prod*(term1+term2))
  # independent finite difference holding the normalization at center fixed; same draws.
  h=1e-4;ratio_lo=math.exp(-h*(2*p*divB+2*q*divC));ratio_hi=1/ratio_lo
  def full(s):
   AA,_=normdet(zB,a*s,lowerB,divB);BB,_=normdet(zC,b*s,lowerC,divC);return np.mean(AA**p*BB**q)
  fd=(ratio_hi*full(math.exp(h))-ratio_lo*full(math.exp(-h)))/(2*h)
  vals.append([float(a),float(b),float(estimate),float(fd)])
 return float(L),vals

num=[]
for case_id,(N,k,ell,p,q) in enumerate([(3,3,2,.49,.17),(4,4,3,.24,1.3),(3,3,1,.51,.08)]):
 R=rng.normal(size=(k+ell,k+ell));K=R@R.T/(k+ell)+.5*np.eye(k+ell)
 for case in ['both','B_only','C_only','B_zero_other']:
  L,vals=run_case(N,k,ell,p,q,K,case,20270104+case_id)
  num.append(dict(N=N,k=k,ell=ell,p=p,q=q,regime=case,limit=L,vals=vals));print(N,ell,p,q,case,'positive limit',round(L,5),'last estimate/fd',vals[-1][2:],flush=True)
  assert L>0
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(exact=exact,numerical=num),indent=2)+'\n')
