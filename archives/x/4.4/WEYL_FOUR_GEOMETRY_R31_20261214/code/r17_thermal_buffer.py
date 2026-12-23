import numpy as np
from scipy.linalg import eigh, expm
from scipy.special import expit
import json
from pathlib import Path
# Original two-orbital hopping blocks, open cubic subregions.
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.]); hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
def ball(r): return sorted((x,y,z) for x in range(-r,r+1) for y in range(-r,r+1) for z in range(-r,r+1) if abs(x)+abs(y)+abs(z)<=r)
def build(sites,pot,flux):
 ids={p:i for i,p in enumerate(sites)}; h=np.zeros((2*len(sites),)*2,complex)
 for p,i in ids.items():
  h[2*i:2*i+2,2*i:2*i+2]=-2*sz+pot[p]*np.eye(2)
  for j in range(3):
   q=tuple(p[k]+(k==j) for k in range(3))
   if q in ids:
    l=ids[q]; v=hops[j]*np.exp(1j*flux*p[0]*(j==1));h[2*i:2*i+2,2*l:2*l+2]=v;h[2*l:2*l+2,2*i:2*i+2]=v.conj().T
 return h
def f(h,b,mu):
 e,v=eigh(h);return (v*expit(-b*(e-mu)))@v.conj().T
rng=np.random.default_rng(17); outer=ball(3); inner=ball(2); B=ball(1); A=[(0,0,0)]
def idx(s,sub):return [2*s.index(p)+j for p in sub for j in range(2)]
rows=[]
for beta,sigma,flux in [(0.1,0,0),(.2,2,.7),(.5,20,1.57),(2,80,1.2)]:
 pot=dict(zip(outer,sigma*rng.normal(size=len(outer)))); h=build(outer,pot,flux); hs=build(inner,pot,flux); g=f(h,beta,.3); gs=f(hs,beta,.3); i=idx(outer,B); j=idx(inner,B); k=np.arcsinh(np.pi/(10*beta)); D=min(1,2.5*beta*np.exp(-k)); err=np.linalg.norm(g[np.ix_(i,i)]-gs[np.ix_(j,j)],2);assert err<=D+1e-11
 T=.04; u=expm(-1j*T*h); us=expm(-1j*T*hs); a=idx(outer,A); b=idx(inner,A); o=sz; err2=abs(np.trace(o@((u@g@u.conj().T)[np.ix_(a,a)]-(us@gs@us.conj().T)[np.ix_(b,b)]))); eps=np.exp(-2)*np.expm1(5*T*np.sinh(2))/np.sinh(2); bound=2*(2*eps+D);assert err2<=bound+1e-11
 rows.append(dict(beta=beta,sigma=sigma,flux=flux,thermal_error=err,thermal_bound=D,driven_error=err2,driven_bound=bound))
Path(__file__).resolve().parents[1].joinpath('data/r17_verification.json').write_text(json.dumps(rows,indent=2));print(json.dumps(rows,indent=2))
