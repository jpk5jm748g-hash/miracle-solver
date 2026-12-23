"""Exploratory discretized classical R01 SDE; not a continuous-time BER certificate.
Paired coarse/fine Brownian increments, vectorized batches; exact initialization.
Failure: final phase cube or capture energy threshold at s=17. Independent
paths within each run, not repeated-clock or loaded-receiver bit errors.
"""
import numpy as np,json
from pathlib import Path
from scipy.stats import beta as betadist
ROOT=Path(__file__).resolve().parents[1]
THETA=0.001761963069422789; B=.55; K=.4; P0=np.arcsin(B); Q=P0+2*np.pi
BARRIER=2*(np.sqrt(1-B*B)-B*np.arccos(B))

def step(p,v,dt,dw,u):
    lap=np.stack([p[:,0]-p[:,1],2*p[:,1]-p[:,0]-p[:,2],p[:,2]-p[:,1]],axis=1)
    f=-v-np.sin(p)-K*lap+B
    f[:,0]+=u
    return p+dt*v,v+2*dt*f+2*np.sqrt(2*THETA)*dw

def failure(p,v):
    energy=.25*np.sum(v*v,axis=1)+np.sum(np.cos(Q)-np.cos(p)-B*(p-Q),axis=1)+K/2*np.sum(np.diff(p,axis=1)**2,axis=1)
    return (np.min(p,axis=1)<=np.pi-P0)|(np.max(p,axis=1)>=3*np.pi-P0)|(energy>=BARRIER),energy

def run(n=20000,dt=.005,seed=20261127,batch=1000):
    rng=np.random.default_rng(seed); count=[0,0]; disagree=0; sumerr=0; maxerr=0
    for start in range(0,n,batch):
        m=min(batch,n-start); p=np.full((m,3),P0); v=np.zeros_like(p); pc=p.copy();vc=v.copy()
        for j in range(round(17/(2*dt))):
            u=1.2 if j<round(5/(2*dt)) else 0
            dw1=rng.normal(size=p.shape)*np.sqrt(dt);dw2=rng.normal(size=p.shape)*np.sqrt(dt)
            p,v=step(p,v,dt,dw1,u);p,v=step(p,v,dt,dw2,u);pc,vc=step(pc,vc,2*dt,dw1+dw2,u)
        f,en=failure(p,v);fc,enc=failure(pc,vc); count[0]+=int(f.sum());count[1]+=int(fc.sum());disagree+=int(np.sum(f!=fc));err=np.max(abs(p-pc),axis=1);sumerr+=float(err.sum());maxerr=max(maxerr,float(err.max()))
    # Marginal two-sided Clopper-Pearson interval for each DISCRETIZED model only.
    def ci(k):return [0 if k==0 else float(betadist.ppf(.025,k,n-k+1)),1 if k==n else float(betadist.ppf(.975,k+1,n-k))]
    return dict(n=n,seed=seed,dt_fine=dt,dt_coarse=2*dt,failures_fine=count[0],failures_coarse=count[1],fine_CP95=ci(count[0]),coarse_CP95=ci(count[1]),paired_disagreement=disagree,mean_phase_difference=sumerr/n,max_phase_difference=maxerr,scope='Numerical Euler-Maruyama, exact initial state, terminal capture-test failure only; finite sample intervals concern discretized models, not exact SDE or hardware. No bound on time discretization bias.')
if __name__=='__main__':
    out=run();(ROOT/'data/jtl_stochastic_mc.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
