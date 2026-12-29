"""Independent numerical audit of the four-row derivative law.
The finite difference is evaluated directly on two real rows, not via Laplace transforms.
Outputs are sanity checks, not rigorous numerical bounds.
"""
from scipy.stats import qmc
from scipy.special import ndtri
import numpy as np,json
from pathlib import Path

rng=np.random.default_rng(2812260420)
def eval_case(p,q,rho,U,w,pow2,seed):
    dU=np.outer(w,w)
    h=1e-5*min(1.,np.linalg.eigvalsh(U)[0]/np.dot(w,w))
    Mplus=np.linalg.cholesky(U+h*dU).T
    Mminus=np.linalg.cholesky(U-h*dU).T
    M=np.linalg.cholesky(U).T
    z2=ndtri(qmc.Sobol(4,scramble=True,seed=seed).random_base2(pow2)).reshape(-1,2,2)
    z2[:,:,1]=rho*z2[:,:,0]+np.sqrt(1-rho*rho)*z2[:,:,1]
    def f(M):
        z=z2+M
        R=np.sum(z[:,:,0]**2,axis=1);S=np.sum(z[:,:,1]**2,axis=1)
        return R**p*S**q
    fd=np.mean(f(Mplus)-f(Mminus))/(2*h)
    z4=ndtri(qmc.Sobol(8,scramble=True,seed=seed+10000).random_base2(pow2)).reshape(-1,4,2)
    z4[:,:,1]=rho*z4[:,:,0]+np.sqrt(1-rho*rho)*z4[:,:,1]
    z4[:,:2,:]+=M
    R=np.sum(z4[:,:,0]**2,axis=1);S=np.sum(z4[:,:,1]**2,axis=1)
    T=R**(p-1)*S**(q-1)
    a,b=w
    law=np.mean(T*(p*a*a*S+q*b*b*R-p*q*(2*a*a+2*b*b-4*rho*a*b)))
    D=np.array([[np.mean(T*S)/np.mean(T)/q-2,2*rho],[2*rho,np.mean(T*R)/np.mean(T)/p-2]])
    return dict(fd=float(fd),law=float(law),relative_gap=float(abs(fd-law)/max(abs(fd),abs(law),1e-12)),eig=float(np.linalg.eigvalsh(D)[0]))
records=[]
for i in range(16):
    p,q=rng.uniform(1.05,2.6,size=2)
    rho=float(rng.uniform(-.98,.98))
    if i%2==0:rho=float((-1)**i*.95/np.sqrt(p*q))
    M=rng.normal(size=(2,2))*[.3,1,2][i%3]
    U=M.T@M+.03*np.eye(2);w=rng.normal(size=2)
    values=[eval_case(p,q,rho,U,w,k,100+i) for k in (16,18)]
    records.append(dict(p=p,q=q,rho=rho,U=U.tolist(),w=w.tolist(),pq_rho2=p*q*rho*rho,small=values[0],refined=values[1]))
    print(i,values[1]['relative_gap'],flush=True)
ans=dict(cases=records,max_small_gap=max(c['small']['relative_gap'] for c in records),max_refined_gap=max(c['refined']['relative_gap'] for c in records),median_refined_gap=float(np.median([c['refined']['relative_gap'] for c in records])))
Path(__file__).with_name('audit_fractional_derivative.json').write_text(json.dumps(ans,indent=2)+'\n')
print({k:v for k,v in ans.items() if k!='cases'})
