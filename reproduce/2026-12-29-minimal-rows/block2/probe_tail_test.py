"""For N=2, alpha=1, unit wide target, exact tail test beyond powers.
A signed gamma-mixture tail at shape 1 is exp(-x)(sum g+(g1+g2)x+g2 x²/2).
Explore a deterministic family; no implication to arbitrary tail order."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"block1"))
from explore_scalar_power import mix
from fractions import Fraction as F
import itertools as it,random,json
def cross(L):return [[sum(row[i]*row[j] for row in L) for j in range(3)] for i in range(3)]
def test(C,K):
    g=mix(2,C,K); M=sum(g);A=g[2]/2;B=g[1]+g[2]
    if A>0 and B<0:
        x=-B/(2*A);val=M+B*x+A*x*x
    else:x=F(0);val=M
    return val,x,g
best=None;bad=None;n=0
for eps,x,load,amp in it.product([F(1,1000),F(1,10),F(1)],[F(1,5),F(1),F(3),F(10),F(50)],[F(1,10),F(1),F(3),F(10)],[F(1,3),F(1),F(3),F(10),F(40)]):
    a=[amp,F(0),x]
    C=[[a[i]*a[j]+eps*int(i==j) for j in range(3)] for i in range(3)]
    K=cross([[F(1),F(0),-load],[F(0),F(1),F(0)]])
    val,y,g=test(C,K);rat=val/sum(g);n+=1
    if best is None or rat<best[0]:best=(rat,y,g,C,K)
    if val<0:bad=(C,K,y,val,g);break
print('count',n,'first counterexample',bad,'worst',best)
with open("probe_tail_test.json","w") as f:json.dump({"fixtures":n,"bad":str(bad),"worst":str(best)},f,indent=2)
