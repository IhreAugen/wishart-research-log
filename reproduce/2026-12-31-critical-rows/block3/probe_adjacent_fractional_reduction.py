"""Bounded discovery-only stress for adjacent scalar-first (1,3,2), N=3.
Integrate the independent last B column analytically (noncentral chi-square 1);
differentiate exact conditional row-reduction readout along log x.
Randomized Sobol only; near-zero derivatives are not certificates.
"""
import numpy as np
from scipy.special import ndtri,hyp1f1
from scipy.stats import qmc
from pathlib import Path
import json, warnings

def samples(m,seed,rho):
    z=ndtri(qmc.Sobol(12,scramble=True,seed=seed).random_base2(m)).reshape(-1,3,4)
    B=z[:,:,:2];C=B*rho+z[:,:,2:]*np.sqrt(1-rho*rho)
    # pair first-row sign antithetic while preserving lower rows
    B=np.concatenate((B,B*np.array([-1,1,1])[None,:,None]),axis=0)
    C=np.concatenate((C,C*np.array([-1,1,1])[None,:,None]),axis=0)
    def prep(M):
        Q=M[:,1:,:]
        D=np.linalg.det(Q)**2
        # reconstruct inverse quadratic via solving Q^T * coords = row (2 x 2)
        inv=np.linalg.inv(Q.transpose(0,2,1))
        return np.log(D),inv,np.einsum("nij,nj->ni",inv,M[:,0,:])
    return prep(B),prep(C)
def derivative(data,u,a,b,q,p,x):
    (logD,inv,g),(logE,inv2,h)=data
    U=np.einsum("nij,j->ni",inv,u)
    V=np.einsum("nij,j->ni",inv2,b)
    t=np.sqrt(x)
    yv=g+t*U;zv=h+t*V
    y=np.sum(yv*yv,axis=1);z=np.sum(zv*zv,axis=1)
    yd=t*np.sum(yv*U,axis=1)/(1+y);zd=t*np.sum(zv*V,axis=1)/(1+z)
    w=x*a*a/(1+y)
    f=hyp1f1(-q,.5,-w/2);df=q*hyp1f1(1-q,1.5,-w/2)
    T=w*df/f
    L=q*(logD+np.log1p(y))+p*(logE+np.log1p(z))+np.log(f)
    score=q*yd + T*(1-yd) + p*zd
    weights=np.exp(L-L.max())
    mu=float(weights@score/weights.sum())
    # report an effective concentration, not independent-sample CI
    neff=float(weights.sum()**2/(weights@weights))
    return mu,neff
def run_fixture(f,m,seed,xs):
    rho=np.array(f["rho"]);u=np.array(f["u"]);b=np.array(f["b"]);a=f["a"];q=f["q"];p=f["p"]
    data=samples(m,seed,rho)
    return [derivative(data,u,a,b,q,p,x) for x in xs]
def main():
    rng=np.random.default_rng(20261231)
    fixtures=[]
    # balanced hard-case modes: nearly parallel residuals, oblique loading and opposite means.
    for i in range(96):
        rho=np.array([rng.choice([.4,.85,.97,.999]),rng.choice([.1,.7,.95,.999])])
        q=float(rng.choice([.08,.25,.49,.51,.8,1.3,2.7,4.]))
        p=float(rng.choice([.08,.3,.7,1.2,2.2,4.]))
        u=rng.normal(size=2);u/=np.linalg.norm(u)
        b=-u*np.exp(rng.uniform(-1.6,1.6))+rng.normal(size=2)*rng.choice([.0,.2,1.])
        a=float(np.exp(rng.uniform(-2,2.5)))
        scale=np.sqrt(np.dot(u,u)+np.dot(b,b)+a*a)
        fixtures.append(dict(rho=rho.tolist(),q=q,p=p,u=(u/scale).tolist(),b=(b/scale).tolist(),a=a/scale))
    xs=np.exp(np.linspace(np.log(.1),np.log(100),17))
    rec=[]
    for i,f in enumerate(fixtures):
        v=run_fixture(f,12,830+i,xs)
        j=int(np.argmin([z[0] for z in v]))
        row=dict(**f,x=float(xs[j]),score=v[j][0],neff=v[j][1]);rec.append(row)
        if i%16==0:print(i,row,flush=True)
    rec.sort(key=lambda r:r["score"])
    confirm=[]
    for r in rec[:12]:
        values=[]
        for j in range(8):
            values.append(run_fixture(r,16,2000+j,[r["x"]])[0][0])
        row=dict(**r,replicate_scores=values,mean=float(np.mean(values)),se=float(np.std(values,ddof=1)/np.sqrt(len(values))))
        confirm.append(row);print("confirm",row,flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(scope="Discovery only; no sign certificate",screen_m=12,screen_n=len(fixtures),x_grid=xs.tolist(),screen_min=rec[:20],confirm=confirm),indent=2)+'\n')
if __name__=="__main__": main()
