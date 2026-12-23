#!/usr/bin/env python3
"""Outward charge-lattice Galerkin residual diagnostic; one-layer embedding contains every single hop. No time-continuous interval enclosure."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np,json
from scipy.linalg import eigh,solve
from scipy.interpolate import CubicSpline
from scipy.sparse import block_diag,csr_matrix
from pathlib import Path
from r06_bridge import matrices,fold
from r07_gate import T,D,lam0
P=Path(__file__).resolve().parent

def labels(n,m,p,q):
 return [(j,int(a),int(b)) for j in range(-m,m+1) for a in fold(n,p,j%2)[2] for b in fold(n,q,j%2)[2]]
def run(n,m,k,p,q,dt):
 H,L,V=matrices(n,m,p,q,D);blocks=[];es=[];idx=0
 for j in range(-m,m+1):
  dim=len(fold(n,p,j%2)[2])*len(fold(n,q,j%2)[2]);E,U=eigh(H[idx:idx+dim,idx:idx+dim].toarray(),subset_by_index=[0,min(k*k,dim)-1]);blocks.append(U);es.extend(E);idx+=dim
 W=block_diag(blocks,format='csr');ks=[b.shape[1] for b in blocks];off=np.r_[0,np.cumsum(ks)];S=[]
 for j in range(m+1):
  for a in range(ks[m+j]):
   v=np.zeros(len(es));v[off[m+j]+a]=1 if j==0 else 1/np.sqrt(2)
   if j:v[off[m-j]+a]=1/np.sqrt(2)
   S.append(v)
 W=W@np.array(S).T;labels0=labels(n,m,p,q);labels1=labels(n+1,m+1,p,q);ix={a:i for i,a in enumerate(labels1)};embed=np.zeros((len(labels1),W.shape[1]));embed[[ix[a] for a in labels0]]=W
 Hb,Lb,Vb=matrices(n+1,m+1,p,q,D);W=embed;A=W.T@(Hb@W);B=W.T@(Lb@W);C=W.T@(Vb@W);RA=Hb@W-W@A;RB=Lb@W-W@B;RC=Vb@W-W@C; # Gram for stable residual calculation; directly use full residual at samples.
 # use skinny stacked Gram via QR; QR of residual block yields norm without cancellation in Gram.
 _,R=np.linalg.qr(np.c_[RA,RB,RC],mode='reduced');d=A.shape[0];rA,rB,rC=np.split(R,3,axis=1);I=np.eye(d);peak=np.sqrt(lam0*D/2)
 def ham(t):
  s=np.sin(np.pi*t/T);return A+lam0*s*s*B+peak*s*C
 def res(t,v):
  s=np.sin(np.pi*t/T);return 2*np.pi*np.linalg.norm((rA+lam0*s*s*rB+peak*s*rC)@v)
 ts=np.linspace(0,T,129);g=CubicSpline(ts,[eigh(ham(t),eigvals_only=True,subset_by_index=[0,0])[0] for t in ts]);v=np.zeros(d,complex);v[0]=1;N=round(T/dt);dt=T/N;root=np.sqrt(3)/6;prev=res(0,v);r0=prev;mx=prev;integ=0.
 for i in range(N):
  t=i*dt;t1=t+dt*(.5-root);t2=t+dt*(.5+root);F1=-2j*np.pi*(ham(t1)-g(t1)*I);F2=-2j*np.pi*(ham(t2)-g(t2)*I);M=np.block([[I-dt*.25*F1,-dt*(.25-root)*F1],[-dt*(.25+root)*F2,I-dt*.25*F2]]);K=solve(M,np.r_[F1@v,F2@v],check_finite=False);v+=dt*.5*(K[:d]+K[d:]);r=res(t+dt,v);integ+=dt*(prev+r)/2;prev=r;mx=max(mx,r)
 return dict(parity=[p,q],dimension=d,embedded_dimension=len(labels1),initial_residual_rad_per_ns=r0,max_sample_residual_rad_per_ns=mx,trapezoid_outward_residual=integ,leak=float(np.linalg.norm(v[1:])**2))
if __name__=='__main__':
 import sys
 n,m,k=map(int,sys.argv[1:4]);dt=float(sys.argv[4]);out=[]
 for p,q in [(1,1),(1,-1),(-1,1),(-1,-1)]:
  v=run(n,m,k,p,q,dt);print(v,flush=True);out.append(v)
 (P/f'r08_gate_residual_n{n}_m{m}_k{k}.json').write_text(json.dumps(dict(n=n,m=m,k=k,dt=dt,sectors=out,scope='Outward residual at grid points, trapezoid estimate; no temporal or rounding certificate. One-layer embedding exact support for single hops.'),indent=2))
