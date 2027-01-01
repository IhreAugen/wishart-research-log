"""Exact two-scalar LT criterion and correlated independent-QMC active-block replay."""
import itertools,json
from pathlib import Path
import sympy as S
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc,poisson,beta,gamma,nbinom
from verify_multiscalar_higher_rank import Kdet,detpow
R=S.Rational
def exact():
    a,b=S.symbols('a b')
    rho,r11,r12,r22=S.symbols('rho r11 r12 r22')
    V=S.Matrix([[1,rho],[rho,1]])
    W=S.Matrix([[r11,r12],[r12,r22]])
    d=1-rho*rho;x=1+2*d*a;y=1+2*d*b;u=W.det()/d
    E=d-r11-r22+(1+rho*rho)*u
    P=u+((r11-u)*x+(r22-u)*y+E)/(x*y-rho*rho)
    F=(S.eye(2)+2*W*S.diag(a,b)).det()/(S.eye(2)+2*V*S.diag(a,b)).det()
    assert S.factor(P-F)==0
    z,w=S.symbols('z w',positive=True)
    T=S.factor(P.subs({a:(z-1)/(2*d),b:(w-1)/(2*d)}))
    # derivative in x,y at x=y=L; L^4 times leading mixed derivative = E
    L=S.symbols('L',positive=True)
    assert S.factor(S.limit((L**4*S.diff(T,z,w)).subs({z:L,w:L}),L,S.oo)-E)==0
    out=[]
    for rh,g in [(R(1,5),S.eye(2)/4),(R(1,2),S.eye(2)/10),(R(0),S.Matrix([[R(1,3),R(-1,7)],[R(-1,7),R(1,4)]])),(R(1,2),S.Matrix([[R(1,10),R(1,10)],[R(1,10),R(1,10)]]))]:
        V=S.Matrix([[1,rh],[rh,1]]);W=V-g;dd=1-rh**2;uu=W.det()/dd;ee=dd-W[0,0]-W[1,1]+(1+rh*rh)*uu
        assert W.det()>0
        assert W[0,0]-uu>=0 and W[1,1]-uu>=0
        out.append(dict(rho=str(rh),G=str(g),constant=str(uu),E=str(ee),positive=bool(ee>=0)))
        if ee<0:
            val=S.diff(F,a,b).subs({rho:rh,r11:W[0,0],r12:W[0,1],r22:W[1,1],a:100,b:100})
            assert val<0
            out[-1]['negative_mixed_derivative_at_100']=str(val)
    return out
def simulation(f,m,seed,mix):
    N=3;d=2;k=3;s=2;C=np.eye(2)/2;rho=f['rho'];S0=np.array([[1,rho],[rho,1]]);K=np.linalg.inv(S0);q=f['q'];h=np.array(f['h']);u=np.array(f['u']);b=np.array(f['b']);x=f['x'];h0=K@b
    assert h0[0]*h0[1]>=0
    if mix:
        nv=N*(s+d)+8
        uv=qmc.Sobol(nv,scramble=True,seed=seed).random_base2(m)
        g=ndtri(np.clip(uv[:,:N*(s+d)],1e-15,1-1e-15)).reshape(-1,N,s+d)
        cnt=poisson.ppf(uv[:,-8],x*u[-1]**2/2).astype(int)
        v=np.ones(len(cnt));j=cnt>0;v[j]=beta.ppf(uv[j,-7],N/2+q,cnt[j])
        Y=g[:,:,:s]@np.linalg.cholesky(S0).T
        E=Y@K@C.T+g[:,:,s:]@np.linalg.cholesky(np.eye(d)-C@K@C.T).T
        Y[:,0,:]+=np.sqrt(x*v)[:,None]*b;E[:,0,:]+=np.sqrt(x*v)[:,None]*u[:d]
        Z2=np.sum(Y*Y,axis=1)
        masses=np.array([h0[0]**2,h0[1]**2,2*rho*h0[0]*h0[1]])
        ns=[poisson.ppf(uv[:,-6+i],(1-v)*x*mass/2).astype(int) for i,mass in enumerate(masses)]
        tot=sum(ns);j=tot>0;common=np.zeros(len(tot),int)
        common[j]=nbinom.ppf(uv[j,-3],tot[j],1-rho*rho).astype(int)
        for i,shape in enumerate([ns[0]+ns[2]+common,ns[1]+ns[2]+common]):
            j=shape>0
            Z2[j,i]+=gamma.ppf(uv[j,-2+i],shape[j],scale=2*(1-rho*rho))
        vals=detpow(E,q)*v**(-q)/Kdet(N,d,q)*np.prod((Z2+.2)**h,axis=1)
    else:
        nv=N*(s+k);uv=qmc.Sobol(nv,scramble=True,seed=seed).random_base2(m)
        g=ndtri(np.clip(uv,1e-15,1-1e-15)).reshape(-1,N,s+k)
        C0=np.vstack((C,np.zeros((1,2))));Y=g[:,:,:s]@np.linalg.cholesky(S0).T
        E=Y@K@C0.T+g[:,:,s:]@np.linalg.cholesky(np.eye(k)-C0@K@C0.T).T
        Y[:,0,:]+=np.sqrt(x)*b;E[:,0,:]+=np.sqrt(x)*u
        vals=detpow(E,q)/Kdet(N,k,q)*np.prod((np.sum(Y*Y,axis=1)+.2)**h,axis=1)
    return float(np.mean(vals))
def tests():
    out=[]
    for i,(q,h,x,b) in enumerate([(.17,[.5,1.1],1.1,[.4,.5]),(.64,[1.3,.45],2.6,[-.3,-.8]),(1.6,[.3,.9],3.5,[.7,.6])]):
        f=dict(q=q,h=h,x=x,b=b,rho=.2,u=[.55,-.3,1.2])
        va=[simulation(f,15,411+i*12+j,False) for j in range(8)]
        vb=[simulation(f,15,810+i*12+j,True) for j in range(8)]
        delta=abs(np.mean(va)-np.mean(vb))
        se=np.sqrt(np.var(va,ddof=1)/8+np.var(vb,ddof=1)/8)
        rec=dict(**f,direct=va,mixture=vb,relative_error=float(delta/np.mean(va)),z=float(delta/se))
        out.append(rec);print(i,rec['relative_error'],rec['z'],flush=True)
    return out
if __name__=='__main__':
    out=dict(exact=exact(),qmc=tests())
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
