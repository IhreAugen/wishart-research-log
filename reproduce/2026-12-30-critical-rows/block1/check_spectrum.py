"""Exact algebra + deterministic non-certified quadrature of conditional spectra."""
import itertools, json, math
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.special import logsumexp, expit
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
import sympy as sp

def exact():
  cases=0
  for r in range(2,9):
    P=sp.eye(r)-sp.ones(r)/r
    a=sp.symbols(f'a0:{r}',nonnegative=True)
    H=sp.diag(*a)
    C={}
    for i,j in itertools.combinations(range(r),2):
      c=sp.Symbol(f'c{i}_{j}',nonnegative=True)
      C[i,j]=C[j,i]=c
      v=sp.eye(r)[:,i]-sp.eye(r)[:,j]
      H+=c*v*v.T
    M=-P*H
    for i,j in itertools.permutations(range(r),2):
      assert sp.expand(M[i,j]-a[j]/r-C[i,j])==0
      cases+=1
    assert sp.simplify(sp.ones(1,r)*M)==sp.zeros(1,r)
    # log Vandermonde linear factor + λ-to-log Jacobian
    n=sp.Symbol('n')
    assert sp.expand((n-r-1)/2+1+sp.Rational(r-1,2))==n/2
  x,y,e,t=sp.symbols('x y e t',positive=True)
  assert sp.det(sp.Matrix([x*y,x+y]).jacobian([x,y]))==y-x
  L=[t+e/2-sp.sqrt(e*e+4*e*t)/2,t+e/2+sp.sqrt(e*e+4*e*t)/2]
  assert sp.simplify(L[0]*L[1]-t*t)==0
  for L0,sgn in zip(L,[-1,1]):
    assert sp.simplify(sp.diff(L0,t)-(1+sgn*e/sp.sqrt(e*e+4*e*t)))==0
  return cases

def quadrature(r,k,beta,t,cut=22):
  # Ordered y with gaps >= 0; transformation to fixed-sum hyperplane constant, cancels.
  z,w=leggauss(k);g=(z+1)*cut/2;w=w*cut/2
  gs=np.meshgrid(*([g]*(r-1)),indexing='ij')
  gaps=np.stack(gs,axis=-1)
  lw=np.zeros(gs[0].shape)
  for ax in np.meshgrid(*([np.log(w)]*(r-1)),indexing='ij'):lw+=ax
  ys=np.concatenate([np.zeros(gs[0].shape+(1,)),np.cumsum(gaps,axis=-1)],axis=-1)
  ys-=ys.mean(axis=-1,keepdims=True);ys+=np.log(t)
  lam=np.exp(ys)
  logp=-lam.sum(axis=-1)/2+lw
  for i,j in itertools.combinations(range(r),2):
    d=ys[...,j]-ys[...,i]
    logp+=beta*(d/2+np.log(-np.expm1(-d)))
  p=np.exp(logp-logsumexp(logp))
  axes=tuple(range(r-1))
  # each ordered eigenvalue + all elementary symmetric polynomials + smooth upper rectangle
  values=list(np.sum(p[...,None]*lam,axis=axes))
  for d in range(1,r+1):
    x=sum(np.prod(lam[...,v],axis=-1) for v in itertools.combinations(range(r),d))
    values.append(float(np.sum(p*x)))
  for edge in [np.linspace(-2,1,r),np.linspace(-1,2,r),np.zeros(r)]:
    values.append(float(np.sum(p*np.prod(expit(2*(ys-edge)),axis=-1))))
  return values

def main():
  n=exact()
  out={'exact_offdiagonal_identities':n,'cases':[]}
  for r in [2,3,4]:
    for beta in [0.5,1,2]:
      for t in [.25,.5,1,2,4]:
        a=quadrature(r,48,beta,t);b=quadrature(r,80,beta,t)
        out['cases'].append(dict(r=r,beta=beta,t=t,values=b,max_abs_delta=max(abs(x-y) for x,y in zip(a,b)),max_rel_delta=max(abs(x-y)/max(abs(y),1e-8) for x,y in zip(a,b))))
  comparisons=0;minimum=math.inf
  for r in [2,3,4]:
    for beta in [.5,1,2]:
      cases=[v for v in out['cases'] if v['r']==r and v['beta']==beta]
      for a,b in zip(cases,cases[1:]):
        diffs=[y-x for x,y in zip(a['values'],b['values'])]
        comparisons+=len(diffs);minimum=min(minimum,min(diffs))
        assert min(diffs)>0
  # Independent 1D exact E~Exp(rate1/2) quadrature for r=2 β=1.
  err=0
  for x in out['cases']:
    if x['r']!=2 or x['beta']!=1:continue
    t=x['t']
    for i,sgn in enumerate([-1,1]):
      q=quad(lambda e:(t+e/2+sgn*np.sqrt(e*e+4*e*t)/2)*np.exp(-e/2)/2,0,np.inf,epsabs=1e-11)[0]
      err=max(err,abs(q-x['values'][i]))
    err=max(err,abs(2*t+2-x['values'][2]),abs(t*t-x['values'][3]))
  out.update(comparisons=comparisons,minimum_difference=minimum,max_two_row_exact_error=err,max_refine_relative=max(x['max_rel_delta'] for x in out['cases']))
  Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
  print({k:v for k,v in out.items() if k!='cases'})
if __name__=='__main__':main()
