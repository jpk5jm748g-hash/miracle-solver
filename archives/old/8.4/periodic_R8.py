"""Numerical topology of the lossless directed ring map at nominal frequency.
Not the Chern invariant of the full physical Maxwell spectrum.
"""
import numpy as np,json
from pathlib import Path
p=Path(__file__).parent;d=json.loads((p/'design_R8.json').read_text());rows=json.loads((p/'modes_R8.json').read_text());cand=[r for r in rows if r['resolution']==max(x['resolution'] for x in rows)]
for r in cand:r['Lsite_um']=120*1.55/r['neff_mean'];r['straight_um']=(r['Lsite_um']-2*np.pi*6)/4;r['K']=np.sin(r['kappa_rad_per_um']*r['straight_um'])**2
selected=json.loads((p/'design_screen_R8.json').read_text())['selected']['internal_gap_um'];r=min(cand,key=lambda r:abs(r['gap_um']-selected));theta=r['kappa_rad_per_um']*r['straight_um'];q=4;n=32
P=np.zeros((n,n),complex);links=[]
for y in range(q):
 for j in range(4):P[4*y+(j+1)%4,4*y+j]=1
 for kind in range(2):
  l=16+4*y+2*kind;phi=((y+2)%4-2)*np.pi/2 if kind==0 else 0
  P[l+1,l]=np.exp(1j*(np.pi/2+phi));P[l,l+1]=np.exp(1j*(np.pi/2-phi))
  links.append((4*y+(0 if kind==0 else 1),l,0,0))
  links.append((4*y+2 if kind==0 else 4*((y+1)%q)+3,l+1,1 if kind==0 else 0,1 if kind==1 and y==q-1 else 0))
def calc(kx,ky):
 C=np.eye(n,dtype=complex)
 for s,l,dx,dy in links:
  a=np.exp(1j*(dx*kx+dy*ky));C[s,s]=C[l,l]=np.cos(theta);C[s,l]=1j*np.sin(theta)*a.conjugate();C[l,s]=1j*np.sin(theta)*a
 U=C@P
 assert np.linalg.norm(U.conj().T@U-np.eye(n),2)<1e-12
 e,v=np.linalg.eig(U);ph=np.angle(e);ix=np.argsort(ph);ph=ph[ix];v=v[:,ix]
 # exactly four modes close to 0 in the selected weak-coupling network
 k=np.flatnonzero(abs(ph)<.3); assert len(k)==4,(kx,ky,ph)
 return ph[k],v[:,k]
results=[]
for mesh in (31,61):
 E=np.empty((mesh,mesh,4));V=np.empty((mesh,mesh,n),complex)
 for i in range(mesh):
  for j in range(mesh):
   e,v=calc(2*np.pi*i/mesh,2*np.pi*j/mesh);E[i,j]=e;V[i,j]=v[:,0]
 u=np.sum(V.conj()*np.roll(V,-1,axis=0),axis=-1);v=np.sum(V.conj()*np.roll(V,-1,axis=1),axis=-1);mn=min(abs(u).min(),abs(v).min());u/=abs(u);v/=abs(v)
 ch=float(np.angle(u*np.roll(v,-1,axis=0)*np.roll(u,-1,axis=1).conj()*v.conj()).sum()/(2*np.pi));res=dict(mesh=mesh,chern_lowest_central_eigenphase_band=ch,sampled_indirect_phase_gap=float(E[:,:,1].min()-E[:,:,0].max()),min_adjacent_overlap=float(mn),central_phase_minmax=[[float(E[:,:,k].min()),float(E[:,:,k].max())] for k in range(4)]);results.append(res);print(res)
(p/'periodic_R8.json').write_text(json.dumps(dict(scope='numerical eigenphase line of exact lossless ring map at fixed nominal frequency; not full Maxwell invariant',results=results),indent=2))
