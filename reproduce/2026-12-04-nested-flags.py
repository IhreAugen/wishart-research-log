import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri, multigammaln
rng=np.random.default_rng(20261204)
# Common-Haar compression coupling and interlacing, on strictly
# increasing spectra with lengths 2 through 7.
for m in range(2,8):
    for _ in range(250):
        q,_=np.linalg.qr(rng.normal(size=(m,m)))
        lo=np.sort(rng.uniform(.1,3,m))
        hi=np.sort(lo+rng.exponential(.5,m))
        for r in range(1,m):
            v=q[:,:r]
            x=np.linalg.eigvalsh((v.T*lo)@v)
            y=np.linalg.eigvalsh((v.T*hi)@v)
            assert np.all(x<=y+1e-10)
            assert np.all(lo[:r]<=x+1e-10) and np.all(x<=lo[m-r:]+1e-10)
print('common compression 5,250 checks')
# a=3 rows, center width 3 and nested endpoint ranks 2 and 3,
# compare correlated sample against exact central marginal product.
a=3;p=[.125,.20,.20];s=[1.5,1.5];k=[3,2,3]
lden=sum(-power*d*np.log(2)+multigammaln(a/2-power,d)-multigammaln(a/2,d)
         -power*d*np.log1p(ss) for power,d,ss in zip(p,k,[0]+s))
def logdet(x):
    return 2*np.log(np.linalg.svd(x,compute_uv=False)).sum(-1)
for seed in (42,49,56):
    z=ndtri(qmc.Sobol(24,scramble=True,seed=seed).random_base2(17)).reshape(-1,3,8)
    x=z[:,:,:3]; y=np.sqrt(s[0])*x[:,:,:2]+z[:,:,3:5]; q=np.sqrt(s[1])*x+z[:,:,5:]
    vals=np.exp(-sum(u*logdet(v) for u,v in zip(p,(x,y,q)))-lden)
    print(seed, np.mean(vals), np.std(vals)/np.sqrt(len(vals)))
