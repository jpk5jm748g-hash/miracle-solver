#!/usr/bin/env python3
"""Common electronic frame; explicit finite-channel nuclear kinetic coupling."""
from ecg import *
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags, kron, eye, block_diag
from scipy.sparse.linalg import eigsh

def matrices(p,Rs,k):
 A,b=params(p,R0);ee,C,_=ritz(p,R0);C=C[:,:k];A=A[:,None];b=b[:,None];C0,d=params(p,R0);C0=C0[None,:];d=d[None,:];out=[]
 for R in Rs:
  h=0.
  for swap in [False,True]:
   c=C0[...,::-1,::-1] if swap else C0;v=d[...,::-1] if swap else d
   for s in [1,-1]:h=h+prim(A,b,c,s*v,R)[1]/4
  z=C.T@h@C;out.append((z+z.T)/2)
 return np.array(out)

def solve(Rs,H,N,k):
 x=np.linspace(Rs[0],Rs[-1],N+2)[1:-1];dx=x[1]-x[0];mu=1836.15267343/2;K=1/(2*mu*dx**2);V=CubicSpline(Rs,H[:,:k,:k],axis=0)(x);ev,U=np.linalg.eigh(V);g=U[:,:,0].copy()
 for j in range(1,N):
  if g[j-1]@g[j]<0:g[j]*=-1
 bo,chi=eigh_tridiagonal(2*K+ev[:,0],np.full(N-1,-K),select='i',select_range=(0,1));T=diags([-K*np.ones(N-1),2*K*np.ones(N),-K*np.ones(N-1)],[-1,0,1]);A=kron(T,eye(k),format='csc')+block_diag(list(V),format='csc');e,z=eigsh(A,k=2,sigma=-1.18,which='LM',tol=1e-11);order=np.argsort(e);e=e[order];z=z[:,order].reshape(N,k,2);psi=z[:,:,0];projected=np.einsum('ij,ij->i',g,psi);w=(chi[:,0,None]*g).reshape(-1);r=A@w-bo[0]*w;trial=float(w@(A@w));resid=float(np.linalg.norm(A@w-trial*w));return dict(N=N,k=k,BO_ground_Eh=float(bo[0]),coupled_ground_Eh=float(e[0]),BO_gap_eV=float((bo[1]-bo[0])*EH),coupled_gap_eV=float((e[1]-e[0])*EH),coupled_minus_BO_meV=float((e[0]-bo[0])*EH*1000),ground_channel_population=float(projected@projected),trial_energy_Eh=trial,BO_lift_residual_Eh=float(np.linalg.norm(r)),Rayleigh_residual_Eh=resid,trial_minus_BO_meV=(trial-bo[0])*EH*1000,variational_check=bool(bo[0]-1e-9<=e[0]<=trial+1e-9))
def main():
 p=np.loadtxt(D/'ecg_basis.csv',delimiter=',',skiprows=1);Rs=np.linspace(.7,3.5,71);H=matrices(p,Rs,20);np.savez_compressed(D/'common_frame.npz',R=Rs,H=H);out=[]
 for k,N in [(6,240),(12,240),(20,240),(20,480),(20,720)]:
  a=solve(Rs,H,N,k);assert a['variational_check'];out.append(a);print(a,flush=True)
 (D/'nonadiabatic_results.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
