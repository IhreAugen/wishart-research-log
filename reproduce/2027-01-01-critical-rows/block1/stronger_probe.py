exec(open('bernstein_probe.py').read().split('for name,g in')[0])
# r = a(1-w) + b w and v_1²=w
g1=alpha+beta*b;g2d=alpha+beta*a
l1sq=b*w;l2sq=a*(1-w);d=m[1]+m[2]
D1=g1+c+d*l1sq;D2=g2d+c+d*l2sq
k1sq=a*(beta+gamma*b)**2*w;k2sq=b*(beta+gamma*a)**2*(1-w)
K12d=d*a*b*(beta+gamma*b)*(beta+gamma*a)*w*(1-w)
c0=g1*w+g2d*(1-w)
detD=D1*D2-d*d*l1sq*l2sq
G3=s.expand(c0*detD-D2*k1sq-D1*k2sq+2*K12d)
# c2 exact Schur dot: use c2 scalar + W1 dot m; 
h1=m[0]+m[1]*b;h2=m[0]+m[1]*a
G2=s.expand((h1*w+h2*(1-w)+(m.T*L)[0])*h1*h2 - h2*a*(m[1]+m[2]*b)**2*w - h1*b*(m[1]+m[2]*a)**2*(1-w))
for name,G in [('G2',G2),('G3',G3)]:
 P=s.Poly(s.expand(G.subs({r:(1-w)*a+w*b,q:1+z})),a,b,w,z)
 print(name,P.degree_list(), 'terms',len(P.terms()),flush=True)
 # z left in power basis, other variables Bernstein
 p=np.full(tuple(i+1 for i in P.degree_list()),F(0),dtype=object)
 for ii,co in P.terms():p[ii]=F(co)
 for j,dg in enumerate(P.degree_list()[:3]):
  pp=np.moveaxis(p,j,0)
  for i in range(dg,-1,-1):
   pp[i]=sum(pp[k]*F(comb(i,k),comb(dg,k)) for k in range(i+1))
 print('min',min(p.ravel()),'negative',sum(x<0 for x in p.ravel()),flush=True)
 for j in range(p.shape[-1]):
  print(j,min(p[:,:,:,j].ravel()), sum(x<0 for x in p[:,:,:,j].ravel()),flush=True)
