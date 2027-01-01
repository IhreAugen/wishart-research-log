"""Independent importance-QMC replay of the same frozen direct fixtures.
Inflate residual variances of C and independent B noise and use exact LR.
No new selected cases; prior heavy-tail high-q misses remain recorded.
"""
from check_fractional_inversion import *
def direct_importance(q,rho,u,v,x,seed,power=18):
    z=ndtri(qmc.Sobol(12,scramble=True,seed=seed).random_base2(power)).reshape(-1,3,4)
    scaleC=1+min(q,6)/2.5;scaleE=1.4
    c0=z[:,:,:2]*np.sqrt(scaleC)
    e0=z[:,:,2:]*np.sqrt(scaleE)
    loglr=3*np.log(scaleC)+3*np.log(scaleE)-.5*(scaleC-1)*np.sum(z[:,:,:2]**2,axis=(1,2))-.5*(scaleE-1)*np.sum(z[:,:,2:]**2,axis=(1,2))
    C=c0.copy();B=c0*np.array(rho)+e0*np.sqrt(1-np.array(rho)**2)
    B[:,0,:]+=np.sqrt(x)*np.array(u[:2]);C[:,0,:]+=np.sqrt(x)*np.array(v)
    AB=np.sum(np.cross(B[:,:,0],B[:,:,1])**2,axis=1)
    CB=np.linalg.det(B[:,1:,:])**2
    AC=np.sum(np.cross(C[:,:,0],C[:,:,1])**2,axis=1)
    z=x*u[2]**2
    return np.mean(np.exp(loglr)*(6*z*AB*CB+z*z*CB*CB)*AC**q)/(360*central(q))
def main():
    records=json.loads(Path("check_fractional_inversion.json").read_text())["fixtures"]
    out=[]
    for i,f in enumerate(records):
        vals=[direct_importance(f["q"],f["rho"],f["u"],f["v"],f["x"],810000+10*i+j) for j in range(6)]
        mean=float(np.mean(vals));se=float(np.std(vals,ddof=1)/np.sqrt(len(vals)));pred=f["analytic"]
        rec=dict(f,importance_replicates=vals,importance_mean=mean,importance_se=se,importance_relative_error=float((mean-pred)/pred));out.append(rec)
        print(f["q"],i,pred,mean,se,(mean-pred)/pred,flush=True)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n')
    print("max abs relative",max(abs(f['importance_relative_error']) for f in out))
if __name__=='__main__':main()
