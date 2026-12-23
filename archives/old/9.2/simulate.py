import json, math, itertools, csv, platform
import numpy as np
from scipy import sparse, linalg, constants
from scipy.sparse.linalg import eigsh
from scipy.interpolate import RegularGridInterpolator, CubicSpline
from scipy.integrate import solve_ivp
from scipy.signal import fftconvolve
from scipy.special import erfc
from scipy.optimize import minimize_scalar, root_scalar
from pathlib import Path
D=json.load(open('design.json')); hbar=constants.hbar/constants.e*1e12 # meV ns (1 eV s = 1e12 meV ns)
# 0.0006582 meV ns
kin=constants.hbar**2/(2*D['m_eff_over_me']*constants.m_e)/constants.e*1e21 # meV nm^2
C0=constants.e**2/(4*np.pi*constants.epsilon_0)/constants.e*1e12/D['coulomb_eps'] # meV nm

def transfer(k,z):
 layers=D['layers']; Y=np.zeros_like(k); Ys=[None]*len(layers); nonzero=k>0; q=k[nonzero]; y=None
 for j in range(len(layers)-1,-1,-1):
  d,e,_=layers[j]; v=e*q; Ys[j]=y
  y=v/np.tanh(q*d) if y is None else v*(y+v*np.tanh(q*d))/(v+y*np.tanh(q*d))
 f=np.ones_like(k); zz=z; fac=np.ones_like(q)
 for j,(d,e,_) in enumerate(layers):
  dz=min(zz,d); y=Ys[j]; v=e*q
  if y is None: fac*=np.sinh(q*(d-dz))/np.sinh(q*d)
  else:
   # stable scaled form
   r=y/v; fac*=np.exp(-q*dz)*((1+r)+(1-r)*np.exp(-2*q*(d-dz)))/((1+r)+(1-r)*np.exp(-2*q*d))
  zz-=dz
  if zz<=0:break
 f[nonzero]=fac
 total=sum(d/e for d,e,_ in layers); zz=z; res=0
 for d,e,_ in layers:
  dz=min(zz,d);res+=dz/e;zz-=dz
  if zz<=0:break
 f[~nonzero]=1-res/total
 return f

def fields(step=2):
 lx,ly=D['supercell_nm']; x=np.arange(-lx/2,lx/2,step);y=np.arange(-ly/2,ly/2,step); X,Y=np.meshgrid(x,y,indexing='ij');
 k=2*np.pi*np.hypot(np.fft.fftfreq(len(x),step)[:,None],np.fft.fftfreq(len(y),step)[None,:]); f=transfer(k,D['well_center_depth_nm']); arr=[]
 for center,w in [(-45,44),(0,40),(45,44)]:
  # integrate patch overlap over each grid cell, avoiding mask jitter across grids
  mx=np.clip((np.minimum(x+step/2,center+w/2)-np.maximum(x-step/2,center-w/2))/step,0,1)
  my=np.clip((np.minimum(y+step/2,36)-np.maximum(y-step/2,-36))/step,0,1)
  b=mx[:,None]*my[None,:]; arr.append(np.fft.ifft2(np.fft.fft2(b)*f).real)
 return x,y,np.array(arr)

def orbital_setup(dx,field):
 x0,y0,f=field; lx,ly=D['box_nm']; nx=round(lx/dx)-1;ny=round(ly/dx)-1; dx=lx/(nx+1);dy=ly/(ny+1);x=-lx/2+dx*np.arange(1,nx+1);y=-ly/2+dy*np.arange(1,ny+1); X,Y=np.meshgrid(x,y,indexing='ij');pts=np.stack([X.ravel(),Y.ravel()],axis=1)
 F=np.array([RegularGridInterpolator((x0,y0),i)(pts) for i in f]); lap=lambda n,h:sparse.diags([-np.ones(n-1),2*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csr')/h**2
 K=kin*(sparse.kron(lap(nx,dx),sparse.eye(ny))+sparse.kron(sparse.eye(nx),lap(ny,dy))).tocsr()
 return X,Y,F,K,dx,dy

def solveorb(st,b,n=5):
 X,Y,F,K,dx,dy=st; p=D['plunger_V']; pot=-1000*(p*(F[0]+F[2])+b*F[1]); H=K+sparse.diags(pot); vals,vec=eigsh(H,k=n,sigma=pot.min()-1,which='LM',tol=1e-10); ids=np.argsort(vals);vals=vals[ids];vec=vec[:,ids]
 # symmetric/antisymmetric pairs; localize via projected position
 E=vec[:,:2]; xp=E.T@(X.ravel()[:,None]*E); pos,R=np.linalg.eigh(xp); w=E@R; local=w.T@(H@w); residual=np.linalg.norm(H@vec-vec*vals,axis=0).max();
 return vals,w,pos,local,residual,pot

if __name__=='__main__':
 field=fields();st=orbital_setup(4,field)
 for b in np.linspace(0,.08,17):
  v,w,p,H,r,pot=solveorb(st,b);print(f'{b:.4f} t={(v[1]-v[0])/2:.6g} gap={v[2]-v[1]:.6g} pos={p} E={v[:3]} res={r:.1e}',flush=True)
