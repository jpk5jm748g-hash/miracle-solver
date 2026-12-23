#!/usr/bin/env python3
"""Finite-time isolated bridge: symmetry-adapted spectral Galerkin, fourth-order Gauss collocation. Numerical, not interval."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']: os.environ[k]='1'
import numpy as np, json,sys,time
from scipy.linalg import eigh,solve
from scipy.interpolate import CubicSpline
from scipy.sparse import block_diag
from pathlib import Path
from r06_bridge import matrices,fold
P=Path(__file__).resolve().parent
T=80.; D=100.; lam0=.4408815914241526

def projection(n,m,k,p,q):
 H,L,V=matrices(n,m,p,q,D); bs=[]; es=[]; sizes=[]; idx=0
 for j in range(-m,m+1):
  dim=len(fold(n,p,j%2)[2])*len(fold(n,q,j%2)[2]); sizes.append(dim); B=H[idx:idx+dim,idx:idx+dim].toarray(); E,U=eigh(B,subset_by_index=[0,min(k*k,dim)-1]);bs.append(U); es.extend(E);idx+=dim
 W=block_diag(bs,format='csr');Hd=np.diag(es);Ld=(W.T@L@W).toarray();Vd=(W.T@V@W).toarray()
 # Use common-charge reflection (the initial m=0 state is even).
 ks=[b.shape[1] for b in bs]; off=np.r_[0,np.cumsum(ks)]; cols=[]
 for j in range(m+1):
  l=m-j;r=m+j
  for a in range(ks[r]):
   v=np.zeros(len(es));v[off[r]+a]=1 if j==0 else 1/np.sqrt(2)
   if j:v[off[l]+a]=1/np.sqrt(2)
   cols.append(v)
 S=np.array(cols).T; A=S.T@Hd@S; B=S.T@Ld@S; C=S.T@Vd@S
 return A,B,C

def evolve(A,B,C,lam,dt):
 dim=A.shape[0];I=np.eye(dim);e0=A[0,0]; peak=np.sqrt(lam*D/2);a0=2*np.pi
 def mat(t):
  s=np.sin(np.pi*t/T);return A+lam*s*s*B+peak*s*C
 ts=np.linspace(0,T,129);g=CubicSpline(ts,[eigh(mat(t),eigvals_only=True,subset_by_index=[0,0])[0] for t in ts]);
 v=np.zeros(dim,complex);v[0]=1;N=round(T/dt);dt=T/N;root=np.sqrt(3)/6;maxnorm=0.
 for i in range(N):
  t=i*dt;t1=t+dt*(.5-root);t2=t+dt*(.5+root);F1=-1j*a0*(mat(t1)-g(t1)*I);F2=-1j*a0*(mat(t2)-g(t2)*I)
  M=np.block([[I-dt*.25*F1,-dt*(.25-root)*F1],[-dt*(.25+root)*F2,I-dt*.25*F2]])
  K=solve(M,np.r_[F1@v,F2@v],check_finite=False);v+=dt*.5*(K[:dim]+K[dim:]);maxnorm=max(maxnorm,abs(np.vdot(v,v).real-1))
 phase=float(np.angle(v[0])-a0*(g.integrate(0,T)-e0*T));return dict(dim=dim,phase=phase,leak=float(np.linalg.norm(v[1:])**2),norm_error=maxnorm,return_abs=float(abs(v[0])))

def run(n,m,k,dt,lam=lam0):
 out=[evolve(*projection(n,m,k,p,q),lam,dt) for p,q in [(1,1),(1,-1),(-1,1),(-1,-1)]]; ph=[o['phase'] for o in out];zz=ph[3]-ph[2]-ph[1]+ph[0];err=float(np.angle(np.exp(1j*(zz+np.pi))));bound=max(np.sqrt(o['leak']+abs(o['return_abs']*np.exp(1j*err/4)-1)**2) for o in out)
 return dict(nmax=n,mmax=m,retained_per_charge_block=k*k,dt_ns=dt,lambda_GHz=lam,sectors=out,conditional_phase=zz,phase_error_rad=err,local_phase_corrected_isometry_error=bound)
if __name__=='__main__':
 n,m,k=map(int,sys.argv[1:4]);dt=float(sys.argv[4]);lam=float(sys.argv[5]) if len(sys.argv)>5 else lam0;v=run(n,m,k,dt,lam);print(json.dumps(v,indent=2),flush=True);(P/f'r07_gate_n{n}_m{m}_k{k}_dt{dt:g}_l{lam:.10f}.json').write_text(json.dumps(v,indent=2))
