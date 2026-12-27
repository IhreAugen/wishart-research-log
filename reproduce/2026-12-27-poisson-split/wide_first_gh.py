import numpy as np,json
from scipy.special import roots_hermitenorm
def hgh(p,q,u,v,rho,m):
    x,w=roots_hermitenorm(m);w=w/np.sqrt(2*np.pi)
    a,b=np.meshgrid(x,x,indexing='ij');A=a.ravel();B=b.ravel(); ww=(w[:,None]*w[None,:]).ravel()
    cb=rho*A+np.sqrt(1-rho*rho)*B
    Z=np.stack((A,B),axis=1)
    fsum=0.;h=np.zeros((2,2))
    for i in range(0,len(A),32):
        sl=slice(i,i+32)
        r=(A[sl,None]+u)**2 + A[None,:]**2
        s=(cb[sl,None]+v)**2 + cb[None,:]**2
        F=(r**p)*(s**q)
        weight=ww[sl] @ F
        weight*=ww
        fsum+=weight.sum()
        h+=(Z.T*weight)@Z
    return np.linalg.eigvalsh((h/fsum-np.eye(2))/2).tolist()
if __name__=='__main__':
    cases=[a for a in json.load(open('wide_first_screen.json'))['refined'] if a['eig'][0]<.005]
    res=[]
    for case in cases:
        _,p,q,u,v,rho=case['initial']
        vals=[[m,hgh(p,q,u,v,rho,m)] for m in (24,40,64)]
        res.append(dict(initial=case['initial'],qmc=case['eig'],gauss_hermite=vals))
    print(json.dumps(res,indent=2))
