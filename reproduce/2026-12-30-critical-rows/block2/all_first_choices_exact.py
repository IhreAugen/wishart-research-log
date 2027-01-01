"""Exact same-SPD all-first-choice conditional-moment failures, N=2,p=2.
Raw real Gaussian Wick expansion in t=sqrt(conditioning Gram value).
"""
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
import json,math
def add(P,Q):
    R=defaultdict(F,P)
    for k,v in Q.items():R[k]+=v
    return {k:v for k,v in R.items() if v}
def mul(P,Q):
    R=defaultdict(F)
    for a,v in P.items():
        for b,w in Q.items():R[tuple(i+j for i,j in zip(a,b))]+=v*w
    return {k:v for k,v in R.items() if v}
def power(P,p):
    Y={(0,)*len(next(iter(P))):F(1)}
    for i in range(p):Y=mul(Y,P)
    return Y
def scale(P,a):return {k:v*a for k,v in P.items()}
def var(n,i):
    k=[0]*n;k[i]=1;return {tuple(k):F(1)}
def const(n,x):return {(0,)*n:F(x)}
def wrap(C,means,mode,p=2):
    # means indexed [row][column], pair of constant+coeff*t. residual variables by row.
    d=len(C);n=2*d+1;T=var(n,n-1)
    Z=[[add(var(n,i*d+j),add(const(n,means[i][j][0]),scale(T,means[i][j][1]))) for j in range(d)] for i in range(2)]
    def det(j,k):return add(mul(Z[0][j],Z[1][k]),scale(mul(Z[1][j],Z[0][k]),-1))
    if mode=='wide':
        H=mul(power(det(0,1),2*p),add(power(Z[0][2],2),power(Z[1][2],2)))
    elif mode=='scalar':H=mul(power(det(0,1),2*p),power(det(2,3),2*p))
    else:
        A=power(det(0,1),2*p);B=power(det(2,3),2*p);RZ=add(power(Z[0][4],2),power(Z[1][4],2))
        H={'joint':mul(mul(A,B),RZ),'leaves':mul(A,B),'A':A,'Bz':mul(B,RZ),'B':B,'Z':RZ}[mode]
    @lru_cache(None)
    def wick(a):
        if sum(a)%2:return F(0)
        if not sum(a):return F(1)
        i=next(i for i in range(d) if a[i]);b=list(a);b[i]-=1
        return sum(b[j]*C[i][j]*wick(tuple(b[k]-(j==k) for k in range(d))) for j in range(d) if b[j])
    co=defaultdict(F)
    for k,v in H.items():
        co[k[-1]]+=v*wick(k[:d])*wick(k[d:2*d])
    assert all(v==0 for i,v in co.items() if i%2)
    return [co[2*i] for i in range(max(co)//2+1)]
def val(P,x):return sum(v*x**i for i,v in enumerate(P))
def main():
    r=F(2,5);s=F(1,2);c=F(3,4);p=2;L=F(2)
    Cw=[[1-c*c,0,0],[0,1-r*r,-s*(1+r)],[0,-s*(1+r),1-s*s]]
    Pw=wrap(Cw,[[(c*L,0),(0,0),(0,0)],[(0,0),(0,r),(0,s)]],'wide',p)
    Cz=[[1,0,c,0],[0,1-s*s,0,r+s*s],[c,0,1,0],[0,r+s*s,0,1-s*s]]
    Pz=wrap(Cz,[[(0,0)]*4,[(0,0),(0,s),(0,0),(0,-s)]],'scalar',p)
    print('wide',Pw);print('scalar',Pz)
    assert Pw[1]<0 and Pz[1]<0
    a,b=F(1,10),F(1,5)
    dw=val(Pw,b)-val(Pw,a);dz=val(Pz,b)-val(Pz,a)
    assert dw<0 and dz<0
    detlast=(1+r)*(1-r-2*s*s);assert detlast>0 and c<1
    # Sylvester's criterion: each independent covariance block positive.
    C=[[F(i==j) for j in range(5)] for i in range(5)]
    for i,j,v in [(0,2,c),(1,3,r),(1,4,s),(3,4,-s)]:C[i][j]=C[j][i]=v
    means=[[(0,0)]*5]*2
    J={mode:wrap(C,means,mode,p)[0] for mode in ['joint','leaves','A','Bz','B','Z']}
    wsep=J['joint']-J['A']*J['Bz'];zsep=J['joint']-J['leaves']*J['Z'];nextsep=J['Bz']-J['B']*J['Z']
    assert wsep>0 and zsep<0 and nextsep>0
    out=dict(joint_moments={k:str(v) for k,v in J.items()},wide_separation_gap=str(wsep),scalar_separation_gap=str(zsep),next_separation_gap=str(nextsep),N=2,powers=[2,2,1],r=str(r),s=str(s),c0=str(c),L=str(L),last_det=str(detlast),wide_polynomial=list(map(str,Pw)),scalar_polynomial=list(map(str,Pz)),wide_derivative=str(Pw[1]),scalar_derivative=str(Pz[1]),x0=str(a),x1=str(b),wide_diff=str(dw),scalar_diff=str(dz),wide_diff_float=float(dw),scalar_diff_float=float(dz))
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
if __name__=='__main__':main()
