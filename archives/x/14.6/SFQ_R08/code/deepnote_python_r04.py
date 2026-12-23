"""Equivalent reproduction of the first successful Deepnote R04 block.
The reported results in data/r04_deepnote_results.json come from the actual
Deepnote run, not this local file. Run on Deepnote or other authorized host.
"""
import numpy as np,json
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.stats import beta as bdist
b=.55;k=.4;beta=.5;p0=np.arcsin(b);q=p0+2*np.pi
D=np.array([[1,-1,0],[-1,2,-1],[0,-1,1]],float)
a=6.62607015e-34/(4*np.pi*1.602176634e-19);theta=1.380649e-23*4.2/(a*1e-4);bar=2*(np.sqrt(1-b*b)-b*np.arccos(b))
def rhs(t,z,u):
 p,v=z[:3],z[3:];return np.r_[v,(b+np.array([u,0,0])-v-np.sin(p)-k*D@p)/beta]
def energy(p,v):return beta/2*np.sum(v*v,axis=-1)+np.sum(np.cos(q)-np.cos(p)-b*(p-q),axis=-1)+k/2*np.sum(np.diff(p,axis=-1)**2,axis=-1)
def fail(p,v):return (np.min(p,axis=-1)<=np.pi-p0)|(np.max(p,axis=-1)>=3*np.pi-p0)|(energy(p,v)>=bar)
res={}
for name,u,T in [('original',1.2,5),('selected',2.3,2)]:
 r=[]
 for tol in [1e-9,1e-12]:
  s=solve_ivp(lambda t,z:rhs(t,z,u),(0,T),np.r_[np.full(3,p0),np.zeros(3)],rtol=tol,atol=tol*.01,method='DOP853');z=solve_ivp(lambda t,z:rhs(t,z,0),(T,17),s.y[:,-1],rtol=tol,atol=tol*.01,method='DOP853').y[:,-1];r.append(z.tolist())
 z=np.array(r[-1]);res[name]={'endpoint':r[-1],'energy_EJ':float(energy(z[:3],z[3:])),'max_tol_delta':float(np.max(np.abs(np.array(r[0])-z))),'capture':bool(not fail(z[:3],z[3:]))}
rng=np.random.default_rng(2026112704);n=4096;dt=.005;p=np.full((n,3),p0);v=np.zeros_like(p);pc=p.copy();vc=v.copy()
def step(p,v,h,dw,u):
 f=b-v-np.sin(p)-k*p@D;f[:,0]+=u;return p+h*v,v+h*f/beta+np.sqrt(2*theta)*dw/beta
for j in range(round(17/(2*dt))):
 u=2.3 if j<round(2/(2*dt)) else 0;w1=rng.normal(size=p.shape)*np.sqrt(dt);w2=rng.normal(size=p.shape)*np.sqrt(dt);p,v=step(p,v,dt,w1,u);p,v=step(p,v,dt,w2,u);pc,vc=step(pc,vc,2*dt,w1+w2,u)
f=fail(p,v);fc=fail(pc,vc);kk=int(f.sum());res['MC']={'n':n,'seed':2026112704,'dt':dt,'fail_fine':kk,'fail_coarse':int(fc.sum()),'disagree':int((f!=fc).sum()),'CP95':[0 if kk==0 else float(bdist.ppf(.025,kk,n-kk+1)),1 if kk==n else float(bdist.ppf(.975,kk+1,n-kk))]}
M=12;ratio=.1;annih=np.diag(np.sqrt(np.arange(1,M)),1);B=annih+annih.T;weights=(1-ratio)*ratio**np.arange(M);weights/=weights.sum();H=np.kron(np.array([[0,1],[1,0]]),B)*.02+np.kron(np.eye(2),np.diag(np.arange(M)));U=expm(-1j*H);res['finite_bath_example']={'M':M,'thermal_tail':ratio**M,'wrong_bit':float(np.sum(weights*np.sum(abs(U[M:,:M])**2,axis=0)))};print(json.dumps(res,indent=2))
