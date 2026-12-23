#!/usr/bin/env python3
"""Three internal Jacobi coordinates, J=0, finite ECG surface and scalar trap."""
from polyatomic import *
from scipy.special import roots_legendre, eval_legendre
from scipy.sparse.linalg import eigsh, LinearOperator
from scipy.linalg import eigh
from time import monotonic

def run(nr,ns,nz,nb,dtfs,Tfs):
 p0=np.loadtxt(D/'h3_path_basis.csv',delimiter=',');p=np.r_[p0[:nb],p0[192:208]]
 r=np.linspace(.85,2.65,nr+2)[1:-1];s=np.linspace(.55,6.65,ns+2)[1:-1];z,w=roots_legendre(nz)
 dr=r[1]-r[0];ds=s[1]-s[0];mp=1836.15267343;mur=mp/2;mus=2*mp/3
 V=np.empty((nr,ns,nz));t=monotonic();path=D/f'v5_jacobi_surface_{nr}_{ns}_{nz}_{nb}.npz'
 if path.exists(): V=np.load(path)['V']
 else:
  for i,x in enumerate(r):
   for j,y in enumerate(s):
    for k,c in enumerate(z):
     if k>nz//2:V[i,j,k]=V[i,j,nz-1-k];continue
     g=np.array([[-x/2,0,0],[x/2,0,0],[y*c,y*np.sqrt(1-c*c),0]])
     v1=energy(p,g)[0];v2=energy(p,g[[1,0,2]])[0] if abs(c)>1e-14 else v1
     V[i,j,k]=(v1+v2)/2
   if i%4==0: print('surface',nr,ns,nz,i,monotonic()-t,flush=True)
  np.savez_compressed(path,r=r,s=s,z=z,w=w,V=V)
 V=V-V.min();U=np.stack([np.sqrt(w*(2*l+1)/2)*eval_legendre(l,z) for l in range(nz)],axis=1)
 assert np.max(abs(U.T@U-np.eye(nz)))<1e-12
 def blocks(x,dx,mu):
  A=(np.diag(np.ones(len(x))*2)+np.diag(-np.ones(len(x)-1),1)+np.diag(-np.ones(len(x)-1),-1))/(2*mu*dx**2)
  return [eigh(A+np.diag(l*(l+1)/(2*mu*x*x))) for l in range(nz)]
 rb=blocks(r,dr,mur);sb=blocks(s,ds,mus)
 def transform(a,phase=None):
  b=a@U
  for l,((er,qr),(es,qs)) in enumerate(zip(rb,sb)):
   c=qr.T@b[:,:,l]@qs; c*= (er[:,None]+es[None,:]) if phase is None else phase[l]
   b[:,:,l]=qr@c@qs.T
  return b@U.T
 shape=V.shape;dim=V.size
 def drive(t):
  u=min(t/.75,1.);v=max((t-.75)/.25,0.);sm=lambda x:x*x*(3-2*x)
  return .5*.07*(1-sm(v))*(s[None,:,None]-(5.0+(1.43-5.0)*sm(u)))**2
 def gs(W):
  mat=LinearOperator((dim,dim),matvec=lambda a:(transform(a.reshape(shape))+(V+W)*a.reshape(shape)).ravel(),dtype=float)
  e,u=eigsh(mat,k=2,which='SA',tol=1e-10,v0=np.ones(dim));return e,u[:,0].reshape(shape),float(np.linalg.norm(mat@u[:,0]-e[0]*u[:,0]))
 ei,psi,ri=gs(drive(0));ef,target,rf=gs(0);psi=psi.astype(complex)
 steps=int(np.ceil(Tfs/dtfs));dt=Tfs/steps/.024188843265857
 phase=[np.exp(-1j*dt*(er[:,None]+es[None,:])) for (er,qr),(es,qs) in zip(rb,sb)]
 maxedge=0.;work=0.;old=drive(0)
 def en(a,W):return float(np.real(np.vdot(a,transform(a)+(V+W)*a)))
 for j in range(steps):
  mid=drive((j+.5)/steps);new=drive((j+1)/steps);work+=np.sum(abs(psi)**2*(mid-old))
  vhalf=np.exp(-.5j*dt*(V+mid));psi=psi*vhalf;psi=transform(psi,phase);psi*=vhalf
  work+=np.sum(abs(psi)**2*(new-mid));old=new
  if j%100==0:maxedge=max(maxedge,float(np.sum(abs(psi[[0,-1],:,:])**2)+np.sum(abs(psi[:,[0,-1],:])**2)))
 out=dict(nr=nr,ns=ns,nz=nz,nb=nb+16,Tfs=Tfs,dtfs=Tfs/steps,dimension=dim,initial_energy_shifted_Eh=float(ei[0]),final_ground_shifted_Eh=float(ef[0]),final_gap_Eh=float(ef[1]-ef[0]),final_ground_probability=float(abs(np.vdot(target,psi))**2),norm_error=float(abs(np.vdot(psi,psi)-1)),initial_eig_residual=ri,target_eig_residual=rf,final_energy_Eh=en(psi,0),work_Eh=float(work),energy_ledger_residual_Eh=float(en(psi,0)-ei[0]-work),sampled_edge_mass=maxedge,elapsed_s=monotonic()-t)
 print(out,flush=True);return out
if __name__=='__main__':
 rows=[]
 for nr,ns,nz,nb,dt,T in [(7,17,5,40,.10,200),(7,17,5,40,.05,200),(11,25,7,48,.05,200)]:
  rows.append(run(nr,ns,nz,nb,dt,T));(D/'v5_jacobi.json').write_text(json.dumps(rows,indent=2))
