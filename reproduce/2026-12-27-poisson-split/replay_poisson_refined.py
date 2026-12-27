"""Higher-budget replay of the largest discrepancy in the first mixture panel."""
import json
import numpy as np
from verify_poisson_split import qmc_split
from verify_laplace import polar,mnorm

p,q,a,c,b,rho,x=3.25,.35,-.8,1.5,1.25,.6,.9
target=float(polar(p,q,a,c,b,rho,x,160,1024)[0]/mnorm(2,2,p))
values=qmc_split(p,q,a,c,b,rho,x,steps=19,scrambles=8)
err=float(abs(np.mean(values)-target)/target)
assert err<.004,(target,values,err)
print(json.dumps(dict(target=target,values=values,relative_error=err),indent=2))
