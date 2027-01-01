"""Direct Gaussian draw versus independently marginalized inactive-column formula.
Frozen fractional fixtures, paired common random numbers; numerical sanity only.
No sample sign is used to prove the theorems."""
from scipy.stats import qmc,norm
from scipy.special import hyp1f1,gammaln
import numpy as np, math,json
from pathlib import Path
# N,ell,cross canonical rank,p,q,load seed, case category.
fixtures=[(2,1,1,.50,.17,10,'half'),(3,2,2,.51,.05,11,'half'),(3,2,2,.7,1.3,12,'half'),(3,2,2,1.3,.4,13,'half'),(4,3,3,.5,1.2,14,'half'),(5,4,4,.95,.12,15,'half'),(4,2,2,.13,.23,20,'slack'),(4,2,2,.35,1.3,21,'slack'),(5,2,2,.05,.5,22,'slack'),(5,3,2,.25,.9,23,'slack'),(6,4,4,.1,.7,24,'slack'),(4,4,2,.13,.35,25,'both_saturated'),(5,5,3,.25,.4,26,'both_saturated'),(3,2,2,.05,.3,30,'cap'),(4,3,3,.22,.07,31,'cap'),(5,4,4,.45,.8,32,'cap'),(3,2,2,.25,.4,41,'open'),(4,3,3,.1,.8,42,'open')]
xs=[0,.1,.5,2,8]

def gram(A):
    return np.maximum(np.linalg.det(np.swapaxes(A,-1,-2)@A),0)
def central_const(D,p):
    j=np.arange(1,D+1)/2
    return np.exp(D*p*np.log(2)+np.sum(gammaln(j+p)-gammaln(j)))
def marginal(E,u,v,N,p,x):
    # E is active over d columns; v is inactive loading, arbitrary direction.
    d=E.shape[-1];D=N-d
    A=E.copy();A[:,0,:]+=math.sqrt(x)*u
    DA=gram(A)
    if len(v)==0: return DA**p
    # y^T P_perp y: row leverage of e_1 computed via ordinary solve
    # (all test SPD, rare nulls only due floating roundoff).
    if x==0:noncent=0.
    elif d==0:noncent=x*np.dot(v,v)
    else:
        G=np.swapaxes(A,-1,-2)@A
        row=A[:,0,:,None]
        lev=np.squeeze(np.swapaxes(row,-1,-2)@np.linalg.solve(G,row))
        noncent=np.dot(v,v)*x*np.maximum(0,1-lev)
    return DA**p * central_const(D,p)*hyp1f1(-p,D/2,-noncent/2)
allrows=[]
for N,l,d,p,q,seed,label in fixtures:
    rng=np.random.default_rng(seed);rho=rng.uniform(.65,.98,size=d);a=rng.normal(size=N);b=rng.normal(size=l)
    a*=rng.uniform(.7,2)/np.linalg.norm(a);b*=rng.uniform(.7,2)/np.linalg.norm(b)
    if label=='cap': a[:d]=0.;a[d:]*=3
    if label=='open': # deliberate competing loading regime
        a[:d]=-b[:d]*1.5;a[d:]=2
    # independent residuals E,Z,C uncorrelated part. C_i correlated only E_i for i<d.
    ms=[];rs=[]
    for rep in range(6):
        z=norm.ppf(qmc.Sobol(d=N*(N+l),scramble=True,seed=seed*100+rep).random_base2(15)).reshape((-1,N,N+l))
        B=z[:,:,:N];C=z[:,:,N:].copy();C[:,:,:d]=rho*B[:,:,:d]+np.sqrt(1-rho*rho)*C[:,:,:d]
        direct=[];mix=[]
        for x in xs:
            Bb=B.copy();Cc=C.copy();Bb[:,0,:]+=math.sqrt(x)*a;Cc[:,0,:]+=math.sqrt(x)*b
            f=gram(Bb)**p*gram(Cc)**q;direct.append(f.mean())
            wb=marginal(B[:,:,:d],a[:d],a[d:],N,p,x)
            if l==N:wc=marginal(C[:,:,:d],b[:d],b[d:],N,q,x)
            else:wc=gram(Cc)**q
            mix.append((wb*wc).mean())
        rs.append(direct);ms.append(mix)
    rs=np.array(rs);ms=np.array(ms);D=rs-ms;relative=np.max(abs(D.mean(0))/ms.mean(0));gaps=np.diff(ms,axis=1);gap_m=gaps.mean(0);gap_se=gaps.std(0,ddof=1)/np.sqrt(len(ms))
    minz=np.min(gap_m/np.maximum(gap_se,1e-100));out=dict(N=N,l=l,rank=d,p=p,q=q,label=label,rho=rho.tolist(),u=a.tolist(),v=b.tolist(),xs=xs,raw=rs.tolist(),integrated=ms.tolist(),max_relative_mean_mismatch=float(relative),min_paired_gap_z=float(minz),relative_gaps=(gap_m/ms.mean(0)[:-1]).tolist())
    allrows.append(out);print(label,(N,l,d,p,q), 'direct vs integrated',round(relative,5),'gap z',round(minz,3),flush=True)
Path(__file__).with_suffix('.json').write_text(json.dumps(dict(fixtures=allrows,max_mismatch=max(r['max_relative_mean_mismatch'] for r in allrows),min_theorem_z=min(r['min_paired_gap_z'] for r in allrows if r['label']!='open')),indent=2)+'\n')
