from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations

def mul(a,b):
    c={}
    for i,v in a.items():
        for j,w in b.items():
            c[i+j]=c.get(i+j,0)+v*w
    return {i:v for i,v in c.items() if v}
def add(a,b):
    c=dict(a)
    for k,v in b.items(): c[k]=c.get(k,0)+v
    return {i:v for i,v in c.items() if v}
def square(a):
    return mul(a,a)
powers=[5**i for i in range(15)]
def determinant(rows,columns):
    ans={}
    for p in permutations(range(len(rows))):
        sign=(-1)**sum(p[i]>p[j] for i in range(len(rows)) for j in range(i+1,len(rows)))
        key=sum(powers[5*r+columns[p[i]]] for i,r in enumerate(rows))
        ans[key]=ans.get(key,0)+sign
    return ans
A=square(determinant((0,1,2),(0,1,2)))
B={}
for rows in combinations(range(3),2):
    B=add(B,square(determinant(rows,(3,4))))
H=mul(square(A),square(B))
assert len(H)==5040

def moment(C):
    @lru_cache(None)
    def wick(key):
        if key==0: return 1
        h=key; counts=[]
        for i in range(5): counts.append(h%5); h//=5
        i=next((i for i,c in enumerate(counts) if c),None)
        if i is None: return wick(h)
        counts[i]-=1
        return sum(c*C[i][j]*wick(key-powers[i]-powers[j]) for j,c in enumerate(counts) if c and C[i][j])
    return sum(v*wick(k) for k,v in H.items())

def matrix(d,r,s,g=None,t=0):
    C=[[d*(i==j)+(r if {i,j}=={0,3} else s if {i,j}=={1,4} else 0) for j in range(5)] for i in range(5)]
    if g is not None: C=[[C[i][j]+t*g[i]*g[j] for j in range(5)] for i in range(5)]
    return C

def interp(x):
    a,b,c=x
    q=F(c-4*b+3*a,12)
    return [a,b-a-q,q]

# Wick polynomial degree <=2 in each squared correlation.
# rho=2 is a formal evaluation of the polynomial, not a Gaussian law.
rowcoeff=[interp([moment(matrix(1,r,s)) for s in range(3)]) for r in range(3)]
coeff=list(zip(*(interp([row[j] for row in rowcoeff]) for j in range(3))))
assert coeff==[(43200,115200,23040),(115200,495360,115200),(23040,115200,43200)]
# Independent test at a strictly SPD diagonal residual covariance.
assert moment(matrix(8,3,-4))==sum(coeff[i][j]*F(9,64)**i*F(16,64)**j for i in range(3) for j in range(3))*8**10

# Nonaligned, genuinely non-unit fixture: interpolate the scalar-tilt polynomial
# by finite differences and untilt via chi-square moments.
g=[2,2,1,-2,1]
values=[F(moment(matrix(64,48,32,g,v)),64**10) for v in range(5)]
poly=[F(0)]*5
fall=[F(1)]
for n in range(5):
    for j,z in enumerate(fall): poly[j]+=z*values[0]
    values=[y-x for x,y in zip(values,values[1:])]
    nxt=[F(0)]*(len(fall)+1)
    for j,z in enumerate(fall):
        nxt[j]-=z*n/F(n+1)
        nxt[j+1]+=z/F(n+1)
    fall=nxt
mu=1
out=[]
for j,v in enumerate(poly):
    if j: mu*=2*j+1
    out.append(v/mu)
assert out==list(map(F,('14669235/64','37853865/2048','125807157/262144','11242755/2097152','1808283/67108864')))
print("canonical coefficients:", [[int(v) for v in row] for row in coeff])
print("nonaligned conditional fixture:", list(map(str,out)))
