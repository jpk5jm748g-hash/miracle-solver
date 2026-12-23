"""Exploratory pulse search for unchanged R01 network; independent validation.
Selection is not a global optimization or a continuous SDE certificate."""
from jtl_stochastic_mc import step,failure,P0
import numpy as np,json,csv
from pathlib import Path
from scipy.stats import beta as bd
ROOT=Path(__file__).resolve().parents[1]
def paths(amp,duration,n,dt,seed):
 rng=np.random.default_rng(seed); p=np.full((n,3),P0);v=np.zeros_like(p)
 for j in range(round(17/dt)):
  p,v=step(p,v,dt,rng.normal(size=p.shape)*np.sqrt(dt),np.where(j*dt<duration-1e-9,amp,0))
 return failure(p,v)[0]
def main():
 candidates=np.array([(round(a,2),round(t,2)) for a in np.arange(.8,2.61,.1) for t in np.arange(2,8.01,.5)])
 n=128; k=paths(np.repeat(candidates[:,0],n),np.repeat(candidates[:,1],n),len(candidates)*n,.02,76543).reshape(-1,n).sum(axis=1)
 rows=sorted(zip(k,candidates[:,0],candidates[:,1]),key=lambda z:(z[0],z[1]*z[2]))
 with (ROOT/'data/jtl_pulse_search.csv').open('w') as f:
  w=csv.writer(f);w.writerow(['failed_128','amplitude_Ic','duration_tau']);w.writerows(rows)
 # Compare the top 12 candidates on a separate set; select best for third independent test.
 top=np.array([(a,t) for _,a,t in rows[:12]]);n2=2000
 k2=paths(np.repeat(top[:,0],n2),np.repeat(top[:,1],n2),len(top)*n2,.01,88433).reshape(-1,n2).sum(axis=1)
 ix=min(range(len(top)),key=lambda j:(k2[j],top[j,0]*top[j,1]));a,t=map(float,top[ix]); print('best',a,t,k2[ix],flush=True)
 n3=20000; k3=int(paths(a,t,n3,.005,347215).sum());ci=[0 if k3==0 else float(bd.ppf(.025,k3,n3-k3+1)),1 if k3==n3 else float(bd.ppf(.975,k3+1,n3-k3))]
 out=dict(candidates=len(candidates),stage1_paths_per_candidate=n,stage2_paths_per_candidate=n2,stage2=[dict(a=float(x[0]),duration=float(x[1]),failures=int(y)) for x,y in zip(top,k2)],chosen_amplitude=a,chosen_duration=t,validation_paths=n3,validation_failures=k3,validation_CP95=ci,validation_dt=.005,scope='Independent holdout estimate of discretized terminal capture-test failure only; no continuous-time, hardware or global optimum assertion.')
 (ROOT/'data/jtl_pulse_search.json').write_text(json.dumps(out,indent=2)+'\n'); print(out)
if __name__=='__main__':main()
