"""Annealed RF Laplace transform in a mobile, infinite, ideal Bose bath.
No time grid; statistical bounds assume independent ideal draws.
"""
import json, math, pathlib, numpy as np
from numba import njit

@njit
def simulate(nrep,t,rho,g,sigma,m,M,R,seed):
    np.random.seed(seed)
    mean_n=rho*(2*R)**3; lam=g*(2*math.pi*sigma*sigma)**(-1.5)
    survive=0; total_n=0
    for _ in range(nrep):
        n=np.random.poisson(mean_n); total_n+=n
        if n==0:
            survive+=1; continue
        ne=np.random.poisson(n*lam*t)
        if ne==0:
            survive+=1; continue
        times=np.sort(np.random.random(ne)*t)
        pos=(np.random.random((n,3))*2-1)*R
        last=np.zeros(n); x=np.zeros(3); prev=0.; killed=False
        for j in range(ne):
            s=times[j]; k=np.random.randint(n)
            a=math.sqrt((s-prev)/M); b=math.sqrt((s-last[k])/m)
            d2=0.
            for d in range(3):
                x[d]+=a*np.random.normal(); pos[k,d]+=b*np.random.normal()
                d2+=(pos[k,d]-x[d])**2
            prev=s; last[k]=s
            if np.random.random()<math.exp(-d2/(2*sigma*sigma)):
                killed=True; break
        if not killed: survive+=1
    return survive,total_n

def run():
    rho,g,sigma,m,M,R=.05,50.,1.,1.,1.,10.
    n=20000; out=[]
    for t,seed in [(0.5,621031),(1.,621032)]:
        k,total=simulate(n,t,rho,g,sigma,m,M,R,seed)
        # 4 exp(-2*n*0.013^2)<0.01: simultaneous two-time bound
        eps=.013
        tail=6*rho*g*t*math.exp(-R*R/(2*(sigma*sigma+t*(1/m+1/M))))
        tail_up=math.ceil(tail*1e5)/1e5
        lo=max(0,k/n-eps-tail_up); hi=min(1,k/n+eps)
        row=dict(t=t,rho=rho,g=g,sigma=sigma,m=m,M=M,R=R,n=n,seed=seed,success=int(k),mean_bosons=total/n,estimate=k/n,hoeffding_radius=eps,tail_bound=tail,rounded_tail_bound=tail_up,interval=[lo,hi],F_interval=[-math.log(hi)/t,-math.log(lo)/t])
        assert lo<=hi and hi>=math.exp(-rho*g*t)
        out.append(row); print(json.dumps(row),flush=True)
    assert 4*math.exp(-2*n*.013**2)<.01
    path=pathlib.Path(__file__).resolve().parents[1]/'verification/v6/continuum_poisson.json'
    path.write_text(json.dumps({'coverage':'at least 99% simultaneous under ideal independent draws; no time discretization; floating point/PRNG not certified','results':out},indent=2)+'\n')
if __name__=='__main__': run()
