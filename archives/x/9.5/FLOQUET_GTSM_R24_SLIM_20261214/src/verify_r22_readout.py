import verify_r22_device as v
import numpy as np,json
from pathlib import Path
D=v.D;N=D['N'];P=500000;p=D['readout']['assignment_error'];ell=1-2*p;rng=np.random.default_rng(220322);d=3;idx=np.arange(d**N);digits=np.empty((d**N,N),int);z=idx.copy()
for i in range(N-1,-1,-1):digits[:,i]=z%d;z//=d
values=np.array([1,-1,0]);hh=np.eye(3);hh[:2,:2]=np.array([[1,1],[1,-1]])/np.sqrt(2);S=np.kron(hh,hh.conj());
def sample(rho):
 ret=[]
 for basis in ['Z','X']:
  rr=rho
  if basis=='X':
   for i in range(N):rr=v.apply(rr,S,(i,),N,d)
  probs=np.maximum(np.diag(rr).real,0);probs/=probs.sum();draw=rng.choice(len(probs),P,p=probs);obs=values[digits[draw]];obs=obs*(1-2*(rng.random(obs.shape)<p));s=obs/ell
  en=-v.h*s.mean(axis=1)-v.J*(s*np.roll(s,-1,axis=1)).mean(axis=1) if basis=='Z' else -v.g*s.mean(axis=1)
  ret.append(float(en.mean()))
 return sum(ret),ret
rec,rho=v.run(N,3,.2,'nominal',4,True);rho0=np.zeros_like(rho);rho0[0,0]=1
x,c0=sample(rho0);y,c1=sample(rho);exact=v.energy(rho,N,3)-v.energy(rho0,N,3);R=v.J/ell**2+(abs(v.h)+abs(v.g))/ell;err=2*R*np.sqrt(2*np.log(8/.05)/P)
out={'shots_per_basis_per_endpoint':P,'seed':220322,'simulated_assignment_error':p,'synthetic_initial_estimator':x,'synthetic_final_estimator':y,'synthetic_drift':y-x,'exact_model_drift':exact,'absolute_estimator_error':abs(y-x-exact),'two_endpoint_95pct_Hoeffding_bound':float(err),'passes_statistical_bound':bool(abs(y-x-exact)<=err),'scope':'synthetic shots; perfect leakage classification and known independent binary assignment error conditional on computational outcomes; no measured readout calibration'}
(v.ROOT/'results/r22_readout.json').write_text(json.dumps(out,indent=2));print(out,flush=True);assert err<.02 and out['passes_statistical_bound']
