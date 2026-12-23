"""Canonical bosonic continuum free-energy ratio, marked Poisson estimator.
No time-grid error; finite winding/image truncations bounded in manuscript.
Statistical guarantee assumes ideal random draws and exact arithmetic.
"""
import numpy as np, math, json
from numba import njit
from pathlib import Path

@njit
def choose(cdf):
    x=np.random.random()
    for i in range(len(cdf)):
        if x<cdf[i]: return i
    return len(cdf)-1

@njit
def heat3(r,L,sigma):
    z=1.
    for d in range(3):
        v=r[d]-L*np.floor(r[d]/L+0.5)
        a=0.
        for k in range(-2,3): a+=np.exp(-0.5*((v+k*L)/sigma)**2)
        z*=a/(np.sqrt(2*np.pi)*sigma)
    return z

@njit
def sample(N,L,beta,g,u,sigma,cycles,wind,ns,seed):
    np.random.seed(seed)
    out=np.zeros((ns,2))
    # Every pair has unit envelope, multiplied by the physical coupling.
    bathrate=u*N*(N-1)/2; imprate=g*N; rate=bathrate+imprate
    for s in range(ns):
        ne=np.random.poisson(beta*rate)
        times=np.sort(np.random.random(ne)*beta)
        pos=np.empty((N+1,ne,3))
        offset=0
        # Sequentially partition labels into exchange cycles; final cycle impurity.
        while offset<=N:
            if offset==N: ell=1
            else: ell=choose(cycles[N-offset])+1
            duration=ell*beta
            start=np.random.random(3)*L
            end=start.copy()
            for d in range(3): end[d]+=(choose(wind[ell])-12)*L
            previous=start.copy(); pt=0.
            for j in range(ell):
                for k in range(ne):
                    t=j*beta+times[k]; dt=t-pt; rem=duration-pt
                    previous=previous+(end-previous)*(dt/rem)+np.random.randn(3)*np.sqrt(dt*(duration-t)/rem)
                    pos[offset+j,k]=previous
                    pt=t
            offset+=ell
        wb=1.; wi=1.
        for k in range(ne):
            if np.random.random()*rate<bathrate:
                i=np.random.randint(N); j=np.random.randint(N-1)
                if j>=i: j+=1
                wb*=1-heat3(pos[i,k]-pos[j,k],L,sigma)
            else:
                i=np.random.randint(N)
                wi*=1-heat3(pos[i,k]-pos[N,k],L,sigma)
        out[s,0]=wb; out[s,1]=wb*wi
    return out

def run(N,ns=40000):
    rho=.3; L=(N/rho)**(1/3); beta=.5; g=12.; u=.75; sigma=.5
    wind=np.zeros((N+1,25)); q=np.zeros(N+1)
    for l in range(1,N+1):
        w=np.exp(-np.arange(-12,13)**2*L**2/(2*l*beta))
        wind[l]=np.cumsum(w/w.sum()); wind[l,-1]=1.
        q[l]=(L/np.sqrt(2*np.pi*l*beta)*w.sum())**3
    Z=np.ones(N+1); cycles=np.ones((N+1,N))
    for n in range(1,N+1):
        p=q[1:n+1]*Z[n-1::-1]; Z[n]=p.sum()/n
        cycles[n,:n]=np.cumsum(p/p.sum()); cycles[n,n-1:]=1.
    out=sample(N,L,beta,g,u,sigma,cycles,wind,ns,20261126+N)
    assert np.all(out>=0) and np.all(out<=1)
    d,a=out.mean(axis=0); eps=math.sqrt(math.log(12/.01)/(2*ns))+1e-16
    lo=max(0,(a-eps)/(d+eps)); hi=min(1,(a+eps)/(d-eps))
    result=dict(N=N,L=L,rho=rho,beta=beta,g=g,u=u,sigma=sigma,paths=ns,denominator=d,numerator=a,epsilon=eps,ratio=[lo,hi],free_energy_estimate=-math.log(a/d)/beta,free_energy_interval=[-math.log(hi)/beta,-math.log(lo)/beta],seed=20261126+N)
    print(json.dumps(result),flush=True)
    return result
if __name__=='__main__':
    results=[run(n) for n in (4,8,16)]
    path=Path(__file__).resolve().parents[1]/'verification/v7/CONTINUUM_EXCHANGE_MC.json'
    path.write_text(json.dumps(results,indent=2)+'\n')
