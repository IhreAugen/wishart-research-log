"""Recheck the vertical flux sufficient-proxy failure at a fixed finite point.
High precision numerical integration only; not a Wishart counterexample."""
import mpmath as mp,json
from pathlib import Path
mp.mp.dps=50
r=mp.mpf('.5');p=r/2;mu=mp.mpf(3)
def aval(t):
 S=1+t*t;lam=1/S;z=mu*mu*t*t/S
 h=mp.hyp1f1(-p,mp.mpf('.5'),-z/2);hp=p*mp.hyp1f1(1-p,mp.mpf('1.5'),-z/2);hpp=p*(p-1)/3*mp.hyp1f1(2-p,mp.mpf('2.5'),-z/2)
 J=S**p*h;dl=-mu*mu*hp/h;ddl=mu**4*(hpp/h-(hp/h)**2)
 lap=(4*lam*(1-lam)*ddl+(2-4*lam)*dl)/S
 Jt=J*(r-2*lam*dl)*t/S
 return J*lap+Jt*Jt/J
vals=[]
for T in [1,10,100,1000,10000]:
 pts=[mp.mpf(0),mp.mpf('.1'),mp.mpf('.5'),mp.mpf(1)]+[mp.mpf(10)**j for j in range(1,6) if 10**j<=T]
 if pts[-1]!=T:pts.append(mp.mpf(T))
 f=mp.quad(aval,pts);vals.append([T,mp.nstr(f,40)]);print(vals[-1],flush=True)
assert mp.mpf(vals[-1][1])<0
Path(__file__).with_suffix('.json').write_text(json.dumps(vals,indent=2)+'\n')
