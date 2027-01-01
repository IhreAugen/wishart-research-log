"""Rational signed-precision and mixed log derivative replays, bounded trace tails."""
import sympy as S
import mpmath as mp
import json,itertools
from pathlib import Path
R=S.Rational
def tr_tail(M,m):
    q=max(sum(abs(M[i,j]) for j in range(M.cols)) for i in range(M.rows))
    assert q<1
    return S.factor(M.rows*q**(m+1)/((m+1)*(1-q)))
def normlog(x):return mp.log(mp.mpf(int(x.p))/int(x.q))
def main():
    K=S.Matrix([[3,-1,-R(1,2)],[-1,3,-R(1,3)],[-R(1,2),-R(1,3),3]])
    L=S.Matrix([[6,R(1,2),-R(1,4)],[R(1,2),6,-R(1,6)],[-R(1,4),-R(1,6),6]])
    assert all(M[:i,:i].det()>0 for M in [K,L,L-K] for i in [1,2,3])
    assert L[0,1]*L[0,2]*L[1,2]>0
    for i,j in itertools.combinations(range(3),2):
        assert abs(L[i,j])<=abs(K[i,j])
    S0=K.inv();R0=L.inv();G=S0-R0
    assert G.rank()==3
    rec=[];mp.mp.dps=90
    for a in [(0,0,0),(R(1,5),R(3,4),R(2,7)),(1,3,2),(20,30,40),(100,100,100)]:
        A=2*S.diag(*a)
        KI=(K+A).inv();LI=(L+A).inv()
        derivatives=[S.factor(4*(KI[i,j]**2-LI[i,j]**2)) for i,j in itertools.combinations(range(3),2)]
        assert min(derivatives)>=0
        D=S.diag(*K.diagonal());E=S.diag(*L.diagonal())
        B=(D+A).inv()*(D-K);C=(E+A).inv()*(E-L)
        m=22;X=S.eye(3);Y=S.eye(3);s=0
        for i in range(1,m+1):
            X=X*B;Y=Y*C
            term=S.factor((S.trace(X)-S.trace(Y))/i)
            assert term>=0
            s+=term
        tail=tr_tail(B,m)+tr_tail(C,m)
        diag=sum(normlog((E+A)[i,i]/(D+A)[i,i]) for i in range(3))
        Fexact=normlog((L+A).det()/(K+A).det())-diag
        ss=mp.mpf(int(s.p))/int(s.q)
        err=Fexact-ss
        tol=mp.mpf(int(tail.p))/int(tail.q)
        assert -mp.mpf('1e-80')<=err<=tol+mp.mpf('1e-80')
        rec.append(dict(a=list(map(str,a)),derivatives=list(map(str,derivatives)),trace_error=str(err),tail_bound=str(tol)))
    neg=[]
    for rho,G0 in [(R(1,5),S.eye(2)/4),(R(0),S.ones(2)/4)]:
        upper=S.Matrix([[1,rho],[rho,1]])
        lower=upper-G0
        K0=upper.inv();L0=lower.inv()
        assert abs(L0[0,1])>abs(K0[0,1])
        A=200*S.eye(2)
        mixed=S.factor(4*((K0+A).inv()[0,1]**2-(L0+A).inv()[0,1]**2))
        assert mixed<0
        neg.append(dict(rho=str(rho),G=str(G0),log_mixed_at_100=str(mixed)))
    Path(__file__).with_suffix('.json').write_text(json.dumps(dict(K=str(K),L=str(L),positive=rec,positive_but_not_ID=neg),indent=2)+'\n')
    print('five signed loop checks, two positive-but-not-ID controls passed')
if __name__=='__main__':main()
