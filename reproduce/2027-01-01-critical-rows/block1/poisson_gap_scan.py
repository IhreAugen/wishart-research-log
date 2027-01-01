import numpy as np
for q in [1,1.01,1.5,2,4,5,6,8,10,20,50,100]:
 M=np.array([[1,2*q/3,q*(14*q+11)/15],[2*q/3,4*q*(q-1)/15,2*q*(q-1)*(2*q+1)/15],[q*(14*q+11)/15,2*q*(q-1)*(2*q+1)/15,q*(q-1)*(4*q*q-1)/30]])
 mn=[(1e100,None) for _ in range(3)]
 for a in np.linspace(0,1,21):
  for b in np.linspace(0,1,21):
   W0=np.array([1,a+b,a*b]);m=M@W0
   for w in np.linspace(0,1,21):
    r=a*(1-w)+b*w;L=np.array([1,1+r,r]);n=M@L
    v=np.array([np.sqrt(w),np.sqrt(1-w)])
    p=np.array([np.sqrt(b)*v[0],np.sqrt(a)*v[1]])
    for j,(m1,m2,const) in enumerate([(2*m,np.zeros(3),(q-1)*W0@m+2*W0@n),(q*m+3*n,3*m,q*W0@n),((q+1)*n,(q+1)*m+4*n,0)]):
     g=m1[0]+m1[1]*np.array([b,a]);k=np.sqrt([a,b])*(m1[1]+m1[2]*np.array([b,a]))*v
     D=np.diag(g+m2[0]+m2[1])+(m2[1]+m2[2])*np.outer(p,p)
     val=g@v**2+const-k@np.linalg.solve(D,k)
     val/=max(g@v**2+const,1e-99)
     if val<mn[j][0]:mn[j]=(val,(a,b,w))
 print(q,mn,flush=True)
