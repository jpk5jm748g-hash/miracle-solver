"""Poisson hard-sphere survival. Discrete-path bracketing with analytic bridge/tail errors.
Statistical intervals assume independent ideal samples; RNG/floating point not certified.
"""
import numpy as np, math, json, time
from pathlib import Path
root=Path(__file__).resolve().parents[1]
controls=json.loads((root/'verification/v16/EXACT_BOUNDS.json').read_text())
rho=.05; R=8.; a=1.; t=.5; n=512; dt=t/n; eps=.3; N=4096; batch=128
rng=np.random.default_rng(161211); mean=rho*4*np.pi*R**3/3
results=[]
for mobile in (False,True):
    counts=np.zeros(2,dtype=np.int64); start=time.time()
    for b in range(0,N,batch):
        B=min(batch,N-b); numbers=rng.poisson(mean,size=B); K=int(numbers.max()); mask=np.arange(K)[None,:]<numbers[:,None]
        q=rng.normal(size=(B,K,3));q/=np.linalg.norm(q,axis=2,keepdims=True);q*=R*rng.random((B,K,1))**(1/3)
        q2=np.sum(q*q,axis=2); lo=~np.any(mask&(q2<=(a+eps)**2),axis=1);hi=~np.any(mask&(q2<=a*a),axis=1)
        for j in range(n):
            dq=rng.normal(scale=math.sqrt(dt),size=q.shape)
            if mobile:dq-=rng.normal(scale=math.sqrt(dt),size=(B,1,3))
            d2=np.sum(dq*dq,axis=2);qd=np.sum(q*dq,axis=2)
            s=np.clip(-qd/np.maximum(d2,1e-300),0,1)
            mind2=q2+2*s*qd+s*s*d2
            lo &= ~np.any(mask&(mind2<=(a+eps)**2),axis=1)
            q+=dq;q2=np.sum(q*q,axis=2)
            hi &= ~np.any(mask&(q2<=a*a),axis=1)
        assert np.all(~lo|hi)
        counts+=np.array([lo.sum(),hi.sum()])
    err=math.sqrt(math.log(8/.01)/(2*N)); blo=controls['mc_errors']['bridge_upper'];ext=controls['mc_errors']['outside_upper']
    lower=max(0,counts[0]/N-err-blo-ext);upper=min(1,counts[1]/N+err)
    row=dict(mobile=mobile,N=N,lower_count=int(counts[0]),upper_count=int(counts[1]),lower_estimate=counts[0]/N,upper_estimate=counts[1]/N,hoeffding=err,confidence_interval=[lower,upper],runtime_seconds=time.time()-start)
    print(row,flush=True);results.append(row)
out=dict(seed=161211,rho=rho,R=R,a=a,t=t,steps=n,bridge_radius=eps,results=results,confidence=.99,scope='independent ideal samples; exact analytic Brownian bridge and outside errors; RNG and floating geometry not interval-certified')
(root/'verification/v16/HARD_SPHERE_MC.json').write_text(json.dumps(out,indent=2)+'\n')
