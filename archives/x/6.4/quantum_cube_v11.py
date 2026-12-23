"""Open 3D single cube: compact U(1), staggered fermions, exact Gauss basis.
Not a continuum or relativistic scattering pair count. Ordinary floating point.
"""
import itertools as it, json, math, platform, time
from pathlib import Path
import numpy as np
import scipy
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import expm_multiply
P=Path(__file__).resolve().parent
xyz=list(it.product(range(2), repeat=3)); nv=len(xyz)
edges=[]; axis=[]
for i,x in enumerate(xyz):
 for a in range(3):
  if x[a]==0:
   y=list(x);y[a]=1;edges.append((i,xyz.index(tuple(y))));axis.append(a)
ne=len(edges); D=np.zeros((nv,ne),dtype=int)
for l,(i,j) in enumerate(edges):D[i,l]=1;D[j,l]=-1
bg=np.array([sum(x)%2 for x in xyz]); stag=1-2*bg
# tree: each non-root vertex is attached along its first nonzero coordinate
tr=[]
for j,x in enumerate(xyz[1:],1):
 a=x.index(1);y=list(x);y[a]=0;tr.append(edges.index((xyz.index(tuple(y)),j)))
ch=[l for l in range(ne) if l not in tr]
inv=np.rint(np.linalg.inv(D[1:,tr])).astype(int);assert np.array_equal(inv@D[1:,tr],np.eye(nv-1,dtype=int))
faces=[]
for a,b in it.combinations(range(3),2):
 c=3-a-b
 for f in (0,1):
  x=[0,0,0];x[c]=f; i=xyz.index(tuple(x));x[a]=1;j=xyz.index(tuple(x));x[b]=1;k=xyz.index(tuple(x));x[a]=0;l=xyz.index(tuple(x));v=np.zeros(ne,dtype=int)
  for u,w in ((i,j),(j,k),(k,l),(l,i)):
   if (u,w) in edges:v[edges.index((u,w))]+=1
   else:v[edges.index((w,u))]-=1
  assert not np.any(D@v);faces.append(v)
# arbitrary dimensionless model, not actual hardware parameters
ce=.5; mass=.7; hop=.16; mag=.08; T=2.; amp=.8

def basis(R):
 vals=np.array(list(it.product(range(-R,R+1),repeat=len(ch))),dtype=np.int16)
 states=[]
 for occ in it.combinations(range(nv),nv//2):
  n=np.zeros(nv,dtype=int);n[list(occ)]=1; mask=sum(1<<i for i in occ)
  ls=(n[1:]-bg[1:]-vals@D[1:,ch].T)@inv.T
  good=np.max(abs(ls),axis=1)<=R
  for w,z in zip(vals[good],ls[good]):
   e=np.zeros(ne,dtype=int);e[ch]=w;e[tr]=z
   states.append((mask,*map(int,e)))
 return states

def moves(state):
 mask=state[0];e=np.array(state[1:]);
 for l,(i,j) in enumerate(edges):
  if ((mask>>i)&1)==((mask>>j)&1):continue
  # move j->i raises flux; i->j lowers flux. CAR sign is parity strictly between.
  z=e.copy();z[l]+=1 if mask>>j&1 else -1
  sign=(-1)**((mask & (((1<<max(i,j))-1)^((1<<(min(i,j)+1))-1))).bit_count())
  yield (mask^(1<<i)^(1<<j),*map(int,z)),-hop*sign
 for v in faces:
  for s in (-1,1):yield (mask,*map(int,e+s*v)),-mag

def build(R):
 states=basis(R);idx={s:i for i,s in enumerate(states)}; n=len(states); ee=np.array([s[1:] for s in states]);occ=np.array([[(s[0]>>i)&1 for i in range(nv)] for s in states]); assert not np.any(ee@D.T-occ+bg)
 initial=idx[(sum(int(b)<<i for i,b in enumerate(bg)),*([0]*ne))]; base=ce*(ee**2).sum(1)+mass*(occ@stag); lin=2*ce*ee[:,np.array(axis)==0].sum(1);quad=ce*sum(a==0 for a in axis)
 rr=[];cc=[];vv=[];ext={};er=[];ec=[];ev=[]
 for i,s in enumerate(states):
  for w,c in moves(s):
   j=idx.get(w)
   if j is None:
    j=ext.setdefault(w,len(ext));er.append(j);ec.append(i);ev.append(c)
   else:rr.append(j);cc.append(i);vv.append(c)
 V=coo_matrix((vv,(rr,cc)),shape=(n,n)).tocsr();assert (V-V.T).nnz==0
 B=coo_matrix((ev,(er,ec)),shape=(len(ext),n)).tocsr()
 return states,initial,base,lin,quad,V,B,occ,ee

def run(R,steps):
 states,i,base,lin,quad,V,B,occ,ee=build(R);n=len(states);psi=np.zeros(n,complex);psi[i]=1.;dt=T/steps
 def alpha(t):return amp*np.sin(np.pi*t/T)**2
 def H(t):
  a=alpha(t);return V+diags(base+lin*a+quad*a*a)
 def energy(t,p):return float(np.vdot(p,H(t)@p).real)
 e0=energy(0,psi); prev=e0;wp=wn=0.;leakprev=float(np.linalg.norm(B@psi));leakint=0.; norm=0.; work=0.;prevpower=0.
 for k in range(steps):
  tm=(k+.5)*dt;hh=H(tm);psi=expm_multiply((-1j*dt)*hh,psi,traceA=-1j*dt*hh.diagonal().sum());t=(k+1)*dt
  en=energy(t,psi);de=en-prev;wp+=max(de,0);wn+=max(-de,0);prev=en
  leak=float(np.linalg.norm(B@psi));leakint+=dt*(leak+leakprev)/2;leakprev=leak;norm=max(norm,abs(np.vdot(psi,psi).real-1))
  a=alpha(t);ap=amp*np.pi/T*np.sin(2*np.pi*t/T);power=ap*np.sum(abs(psi)**2*(lin+2*quad*a));work+=dt*(power+prevpower)/2;prevpower=power
 prob=abs(psi)**2; mat=occ[:,bg==0].sum(1);elec=ce*(ee**2).sum(1)
 # purity of matter reduction via common flux configurations
 masks={};fluxes={};r=[];c=[]
 for st in states:r.append(masks.setdefault(st[0],len(masks)));c.append(fluxes.setdefault(st[1:],len(fluxes)))
 X=coo_matrix((psi,(r,c)),shape=(len(masks),len(fluxes))).tocsr();rho=(X@X.getH()).toarray();pur=float(np.trace(rho@rho).real)
 return dict(R=R,steps=steps,dimension=n,gauss_max=0,energy_change=prev-e0,positive_partition_work=wp,negative_partition_work=wn,work_quadrature=work,work_error=abs(work-(prev-e0)),excitation=float(prob@mat),electric_energy=float(prob@elec),matter_purity=pur,flux_leakage_integral_trapezoid=leakint,peak_norm_error=norm)

def main():
 start=time.time();rows=[]
 for R,steps in [(1,120),(1,240),(2,120)]:
  r=run(R,steps);rows.append(r);print(json.dumps(r),flush=True);assert r['peak_norm_error']<1e-10 and r['gauss_max']==0
 out=dict(model='single open 3D cube, spinless staggered fermions, compact U(1), initial checkerboard product state, uniform x-link electric offset',parameters=dict(ce=ce,mass=mass,hop=hop,mag=mag,T=T,amp=amp),rows=rows,python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,elapsed_seconds=time.time()-start)
 (P/'quantum_cube_v11.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
