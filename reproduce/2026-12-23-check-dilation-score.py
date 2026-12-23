from itertools import permutations
from fractions import Fraction as F
from math import prod
from collections import defaultdict

# sparse polynomial in Gaussian coordinates and t, with exact rationals
def const(c,n):return {(0,)*n:F(c)}
def var(k,n):
 a=[0]*n;a[k]=1;return {tuple(a):F(1)}
def add(*xs):
 d=defaultdict(F)
 for x in xs:
  for a,c in x.items():d[a]+=c
 return {a:c for a,c in d.items() if c}
def scale(x,c):return {a:c*v for a,v in x.items() if c*v}
def mul(x,y):
 d=defaultdict(F)
 for a,c in x.items():
  for b,e in y.items():d[tuple(i+j for i,j in zip(a,b))]+=c*e
 return {a:c for a,c in d.items() if c}
def power(x,k):
 y=const(1,len(next(iter(x))))
 for i in range(k):y=mul(y,x)
 return y
def det(A):
 n=len(A);dim=len(next(iter(A[0][0])));tot={}
 for pi in permutations(range(n)):
  v=const((-1)**sum(pi[i]>pi[j] for i in range(n) for j in range(i+1,n)),dim)
  for i,j in enumerate(pi):v=mul(v,A[i][j])
  tot=add(tot,v)
 return tot
def gram(A,cols):
 n=len(A);m=len(cols)
 if n==m:return power(det([[A[i][j] for j in cols] for i in range(n)]),2)
 from itertools import combinations
 return add(*(power(det([[A[i][j] for j in cols] for i in rows]),2) for rows in combinations(range(n),m)))
def moment(k):return 0 if k%2 else prod(range(1,k,2))
def extract(poly):
 N=len(next(iter(poly)))-1; out=defaultdict(F);score=defaultdict(F)
 for a,c in poly.items():
  e=a[-1];v=a[:-1];m=prod(moment(k) for k in v)
  out[e]+=c*m
  score[e]+=c*sum(moment(v[j]+2)*prod(moment(v[i]) for i in range(N) if i!=j) for j in range(N))
 return out,score
fixtures=[
 (2,3,[range(2),range(2,3)],[2,1],[[1,0,0],[F(3,5),F(4,5),0],[F(1,3),F(2,3),F(2,3)]],[0,1,F(-2,3)]),
 (3,5,[range(3),range(3,5)],[1,1],[[1,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[F(3,5),0,0,F(4,5),0],[F(-1,5),0,F(1,10),0,1]],[0,0,1,0,F(4,5)])]
for n,m,blocks,powers,L,g in fixtures:
 N=n*m;dim=N+1;t=var(N,dim); U=[]
 for i in range(n):
  row=[]
  for j in range(m):
   u=add(*(scale(var(i*m+k,dim),F(L[j][k])) for k in range(m)))
   if i==0 and g[j]:u=add(u,scale(t,F(g[j])))
   row.append(u)
  U.append(row)
 M=const(1,dim)
 for cols,p in zip(blocks,powers):M=mul(M,power(gram(U,cols),p))
 mean,score=extract(M); D=2*sum(len(cols)*p for cols,p in zip(blocks,powers));P=sum(p for p in powers)
 assert all((D+N)*v-score[k]==k*v for k,v in mean.items())
 assert all(v==0 for k,v in mean.items() if k%2)
 assert mean[2*P]>0 and all(v==0 for k,v in mean.items() if k>2*P)
 print('rows',n,'widths',[len(x) for x in blocks],'powers',powers,'monomials',len(M),'E F(t)=',[(j,str(v)) for j,v in sorted(mean.items()) if v])
 print('exact score identity, leading degree and derivative coefficient',str(2*P*mean[2*P]))
