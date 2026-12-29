"""Analytic-kernel replay plus noncertified four-row tilted-mean comparisons."""
import mpmath as mp
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri
import json
mp.mp.dps=45
def kernel(r,s,a):
    r,s,a=map(mp.mpf,(r,s,a))
    M=max(r,s);v=min(r,s)/M
    return M**(-2*a)*mp.hyp2f1(a,a-1,2,v*v)
def kernel_check():
    max_rel=mp.mpf(0);rr=[]
    for a in ['.07','.3','.65','.9']:
        for r,s in [('1','0.2'),('0.7','1.1'),('1','0.95'),('1','1.02'),('3','1.25')]:
            r0,s0,aa=map(mp.mpf,(r,s,a))
            integral=2/mp.pi*mp.quad(lambda theta:mp.sin(theta)**2*(r0*r0+s0*s0-2*r0*s0*mp.cos(theta))**(-aa),[0,.1,.5,mp.pi])
            exact=kernel(r,s,a);rel=abs(integral/exact-1);max_rel=max(max_rel,rel)
    for a in ['.1','.4','.75','.95']:
        for r1,r2,s1,s2 in [('.2','.9','.5','1.2'),('.9','1.1','1','2'),('1','2','.5','1.2'),('1','1.01','1','1.001'),('.3','1','.7','4')]:
            D=kernel(r2,s2,a)*kernel(r1,s1,a)-kernel(r2,s1,a)*kernel(r1,s2,a)
            assert D>0
            rr.append(str(D))
    assert max_rel<mp.mpf('1e-35')
    return str(max_rel),len(rr)
def qmc_case(p,q,rho,shift,kind,seed):
    v=1-rho*rho;out=[]
    for it in range(4):
        z=ndtri(qmc.Sobol(d=8,scramble=True,seed=seed*10+it).random_base2(17))
        X=z[:,:4];Y=rho*X+np.sqrt(v)*z[:,4:]
        def summary(U,V):
            r=np.sum(U*U,axis=1);s=np.sum(V*V,axis=1)
            lg=(p-1)*np.log(r)+(q-1)*np.log(s);w=np.exp(lg-lg.max());w/=w.sum()
            M=np.array([w@r,w@s])
            D=np.array([[M[1]/q-2,2*rho],[2*rho,M[0]/p-2]])
            return np.r_[M,np.linalg.eigvalsh(D)[0]]
        zero=summary(X,Y)
        mu=np.zeros(4);nu=np.zeros(4)
        if kind=="zero_X":nu[0]=shift
        else:mu[0]=shift;nu=rho*mu
        plus=summary(X+mu,Y+nu)
        out.append([list(zero),list(plus)])
    mean=np.mean(out,axis=0)
    return dict(p=p,q=q,rho=rho,shift=shift,mode=kind,mean0=list(mean[0]),mean_plus=list(mean[1]),
                difference=list(mean[1]-mean[0]),replicates=out)
def main():
    err,count=kernel_check();print("angular kernel max relative",err,"TP2 fixtures",count,flush=True)
    out=[]
    for case in [(1.7,.3,.97,1.5,"zero_X",701),(5.5,.2,.99,2.0,"zero_X",702),
                 (2.4,.6,.91,3.0,"zero_X",703),(.4,.3,.95,2.0,"zero_X",704),
                 (1.3,2.4,.97,2.0,"matched",705),(4.1,.4,.99,1.3,"matched",706),
                 (.3,3.5,.97,2.0,"matched",707)]:
        d=qmc_case(*case);out.append(d);print(d['mode'],d['p'],d['q'],d['difference'],flush=True)
    with open("verify_boundary_q62.json","w") as f:json.dump(dict(kernel_error=err,TP2_fixtures=count,comparisons=out),f,indent=2)
if __name__=="__main__":main()
