"""Independent deterministic quadratures and direct score checks for fractional rectangle wide-first."""
import json, numpy as np, mpmath as mp
from scipy.stats import qmc,norm
from fractions import Fraction as Q

def integrate(cfg):
    n,p,q,rho,x,y,z=map(mp.mpf,map(str,cfg))
    al=n/2;v=1-rho*rho;N=2**p*mp.gamma(al+p)/mp.gamma(al)
    def TK(s):
        L=1/(1+2*s);vs=v+rho*rho*L
        h=(x-2*rho*(1-L)*z+rho*rho*(1-L)**2*y)/(2*vs)
        pp=L**al*vs**p*mp.exp(-y*s*L)
        T=N*pp*mp.hyp1f1(-p,al,-h)
        K=N*p/(2*al)*pp/vs*mp.hyp1f1(1-p,al+1,-h)
        return T,K,L
    T0,K0,_=TK(mp.mpf(0))
    a0=-mp.diff(lambda s:TK(s)[1],0)
    cq=q/mp.gamma(1-q)
    lo=mp.mpf(-60);hi=mp.mpf(50)
    def f(s,j):
        T,K,L=TK(s)
        if j==0:return K0-K
        if j==1:return K*(1-L)
        if j==2:return K*L*(1-L)
        if j==3:return T*s*L
        if j==4:return K*(1-L)**2
    low=[a0,2*K0,2*K0,T0,0]; high=[K0,0,0,0,0]
    vals=[]
    for j in range(5):
        val=mp.quad(lambda u: f(mp.exp(u),j)*mp.exp(-q*u),[lo,-30,-10,0,10,30,hi])
        val+=low[j]*mp.exp((1-q)*lo)/(1-q)+high[j]*mp.exp(-q*hi)/q
        vals.append(cq*val)
    A,d1,d2,Tdel,Kdel2=vals
    assert abs(Kdel2-(d1-d2))<mp.mpf('1e-12')*(1+d1+d2)
    B=Tdel-rho*rho*Kdel2;C=rho*d1
    gamma=al+p-1
    Blower=al/p*(v*d1+rho*rho*d2)+rho*rho*(d2-d1)
    ratio_margin=(1+1/gamma)*d2-d1-d1*d1/A
    assert B>=Blower-mp.mpf('1e-12')*(1+abs(B))
    assert ratio_margin>=-mp.mpf('1e-12')*(1+abs(d1))
    assert A>0 and B*A-C*C>0
    M=np.array([[float(A),float(C)],[float(C),float(B)]])
    return M, dict(config=cfg,gradient=M.tolist(),eigenvalues=np.linalg.eigvalsh(M).tolist(),B_lower=float(Blower),B_margin=float(B-Blower),gamma_ratio_margin=float(ratio_margin))

def direct(cfg,M,w):
    n,p,q,rho,x,y,z=cfg
    U=np.array([[x,z],[z,y]]); w=np.array(w)
    lam=1/(w@np.linalg.solve(U,w)); V=U-lam*np.outer(w,w)
    ev,P=np.linalg.eigh(V);zrow=P[:,-1]*np.sqrt(ev[-1])
    D=np.array([[1,rho],[rho,1]]);L=np.linalg.cholesky(D)
    score_vec=np.linalg.solve(D,w)/(2*np.sqrt(lam))
    vals=[]
    for seed in range(6):
        G=norm.ppf(qmc.Sobol(2*n,scramble=True,seed=271319+seed).random_base2(18)).reshape(-1,n,2)@L.T
        score=G[:,1,:]@score_vec
        G[:,0,:]+=zrow;G[:,1,:]+=np.sqrt(lam)*w
        f=np.sum(G[:,:,0]**2,axis=1)**p*np.sum(G[:,:,1]**2,axis=1)**q
        vals.append(float(np.mean(f*score)))
    exact=float(w@M@w);err=abs(np.mean(vals)-exact)/exact
    return dict(w=w.tolist(),analytic=exact,score_values=vals,relative=err)
if __name__=='__main__':
    mp.mp.dps=85
    cfgs=[
      (2,.35,.67,.82,2.1,1.4,-1.15),
      (2,.12,.79,.985,.5,2.1,-.65),
      (2,.83,.25,-.86,2.3,.9,1.1),
      (2,.95,.93,.48,.03,.07,.02),
      (2,.2,.15,.999,.08,.12,-.03),
      (3,.55,.48,.63,4.,2.2,-1.3)]
    rows=[]
    for i,cfg in enumerate(cfgs):
        M,row=integrate(cfg)
        if i in (0,1,2,5): row['independent_score']=direct(cfg,M,[.7,-.4] if i!=2 else [.6,.8])
        rows.append(row)
    # Exact negative test for a *bounded* Bernstein test, not for powers.
    A=Q(2,3); B=Q(22,675); C=Q(8,45)
    assert A*B-C*C==Q(-4,405)
    assert A*16+C*2*(-4)*15+B*225==Q(-10,3)
    print(json.dumps(dict(gradient_checks=rows,exact_negative_Bernstein_gradient=[[str(A),str(C)],[str(C),str(B)]],negative_direction='(-4,15)',quadratic='-10/3'),indent=2))
