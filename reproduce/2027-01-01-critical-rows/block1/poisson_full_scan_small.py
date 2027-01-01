import numpy as np
from math import prod
for q in [.01,.1,.25,.49,.5,.51,.75,.99]:
 M=np.array([[1,2*q/3,q*(14*q+11)/15],[2*q/3,4*q*(q-1)/15,2*q*(q-1)*(2*q+1)/15],[q*(14*q+11)/15,2*q*(q-1)*(2*q+1)/15,q*(q-1)*(4*q*q-1)/30]])
 mn=(1e100,None);md=(1e100,None);mc=(1e100,None)
 for n in sorted(set(list(range(1,30))+[40,60,100,200,500,1000,10000])):
  T=[q-.5]+[prod(n-j for j in range(i))/prod(q+.5+j for j in range(i-1)) if n>=i else 0 for i in range(1,5)]
  # coefficient for d_j = (q-2+j) T[j]+j T[j-1]
  z=[0]+[(q-2+j)*T[j]+j*T[j-1] for j in range(1,5)]
  for a in [0,.3,.7,.95,1]:
   for b in [0,.3,.7,.95,1]:
    W0=np.array([1,a+b,a*b]);m=M@W0
    for w in [0,.1,.5,.9,1]:
     r=a*(1-w)+b*w;L=np.array([1,1+r,r]);ml=M@L
     v=np.array([np.sqrt(w),np.sqrt(1-w)])
     p=np.array([np.sqrt(b)*v[0],np.sqrt(a)*v[1]])
     m1=z[2]*m+z[3]*ml;m2=z[3]*m+z[4]*ml;const=z[1]*W0@m+z[2]*W0@ml
     g=m1[0]+m1[1]*np.array([b,a]);k=np.sqrt([a,b])*(m1[1]+m1[2]*np.array([b,a]))*v
     D=np.diag(g+m2[0]+m2[1])+(m2[1]+m2[2])*np.outer(p,p)
     eig=np.linalg.eigvalsh(D).min(); quad=z[2]*W0@m+2*z[3]*W0@ml+z[4]*L@ml
     if eig<md[0]:md=(eig,(a,b,w,n))
     if quad<mc[0]:mc=(quad,(a,b,w,n))
     if np.max(abs(D))==0:val=1.
     else:val=(g@v**2+const-k@np.linalg.solve(D,k))/(g@v**2+const)
     if val<mn[0]:mn=(val,(a,b,w,n))
 print(q,mn,md,mc,flush=True)
