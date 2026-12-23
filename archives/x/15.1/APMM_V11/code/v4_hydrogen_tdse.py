#!/usr/bin/env python3
"""Real 3D Coulomb H atom; linearly polarized field, m=0 partial waves.
Finite radial box negative-energy projector; no CAP or softening. Not H2."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import eigh_tridiagonal, eigh
from scipy.sparse import diags,block_diag,eye
from scipy.sparse.linalg import splu
from pathlib import Path
import json
D=Path(__file__).resolve().parents[1]/'data'
def run(R,dr,lmax,dt,F,omega=.28,cycles=4):
 n=round(R/dr)-1;dr=R/(n+1);r=dr*np.arange(1,n+1);L=lmax+1;off=np.full(n-1,-.5/dr**2);ds=[1/dr**2-1/r+l*(l+1)/(2*r*r) for l in range(L)]
 e,g=eigh_tridiagonal(ds[0],off,select='i',select_range=(0,0));p=np.zeros((L,n),complex);p[0]=g[:,0];p0=p.copy()
 H=block_diag([diags([off,d,off],[-1,0,1]) for d in ds],format='csc');T=cycles*2*np.pi/omega;N=int(np.ceil(T/dt));dt=T/N;I=eye(L*n,format='csc',dtype=complex);B=I-1j*dt/4*H;A=splu(I+1j*dt/4*H)
 l=np.arange(1,L,dtype=float);couple=l/np.sqrt(4*l*l-1);lam,Q=eigh(np.diag(couple,1)+np.diag(couple,-1));phase=-1j*dt*lam[:,None]*r[None,:]
 for j in range(N):
  p=A.solve(B@p.ravel()).reshape(L,n);t=(j+.5)*dt;f=F*np.sin(np.pi*t/T)**2*np.cos(omega*t);p=Q@(np.exp(f*phase)*(Q.T@p));p=A.solve(B@p.ravel()).reshape(L,n)
 norm=np.vdot(p,p).real;pb=0.;nb=0
 for i,d in enumerate(ds):
  ee,u=eigh_tridiagonal(d,off,select='v',select_range=(-2,0));pb+=np.sum(abs(u.T@p[i])**2);nb+=len(ee)
 return dict(R_bohr=R,dr_bohr=dr,lmax=lmax,dt_au=dt,steps=N,field_au=F,omega_au=omega,T_fs=T*.024188843265857,ground_Eh=float(e[0]),norm_error=float(abs(norm-1)),ground_population=float(abs(np.vdot(p0,p))**2),negative_energy_population=float(pb),nonnegative_box_population=float(norm-pb),negative_box_levels=nb,outer_20_percent_probability=float(np.sum(abs(p[:,r>.8*R])**2)),highest_l_population=float(np.sum(abs(p[-1])**2)))
if __name__=='__main__':
 out=[]
 for args in [(60,.2,6,.10,0),(60,.2,6,.10,.0282842712475),(60,.1,8,.05,.0282842712475),(90,.1,10,.05,.0282842712475),(90,.075,10,.04,.0282842712475)]:
  z=run(*args);out.append(z);print(z,flush=True);(D/'v4_hydrogen_tdse.json').write_text(json.dumps(out,indent=2))
