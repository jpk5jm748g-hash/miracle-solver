#!/usr/bin/env python3
"""Local dressed jump-group bath model, first-order CPTP dissipation with split unitary.
Nominal isolated bandpass loading, no derivation of bath grouping or full common bus instrument."""
import os
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np,json,sys,csv
from pathlib import Path
from scipy.linalg import eigh,eigh_tridiagonal
from scipy.linalg.blas import zgemm
def conjugate(K,rho,Kc):
 return np.array([zgemm(1,zgemm(1,K,x),Kc) for x in rho])
P=Path(__file__).resolve().parent;rows=list(csv.DictReader(open(P/'robust_filter.csv')));EC=.22311025;EJ=15.34756270;n=np.arange(-32,33);E,U=eigh_tridiagonal(4*EC*n*n,np.full(len(n)-1,-EJ/2));E-=E[0];M=np.abs(U.T@(n[:,None]*U));ratios=np.array([M[j,j+1]/M[0,1] for j in range(7)])
def run(tone,L,J,dt,copies=5):
 row=rows[tone-1];fr=float(row['fr_GHz']);g=float(row['g_MHz'])/1000;Cp=float(row['Cport_fF'])*1e-15;f=fr;kap=2*np.pi*.008;flux=json.load(open(P/'r08_common_600.json'))['incident_flux']*1e-9;eps=np.sqrt(kap*flux);blocks=[];base=[];a0=0
 for N in range(L+1):
  j=np.arange(min(J,N+1));w,V=eigh_tridiagonal(E[j]-j*fr,g*ratios[j[:-1]]*np.sqrt(N-j[:-1]));blocks.append((w[::-1]+N*fr,V[:,::-1],a0));base.extend((b,N) for b in range(len(j)));a0+=len(j)
 d=len(base);a=np.zeros((d,d));ener=np.zeros(d);jumps={};rates=np.zeros(d);number=np.zeros((d,d));branch=np.array([b for b,N in base]);tot=np.array([N for b,N in base]);
 def response(ff):
  if ff<=0:return 0.
  x=(ff-fr*fr/ff)/.08;gx=1.4*x;aa=1/(2*np.pi*ff*1e9*Cp*50);aa0=1/(2*np.pi*fr*1e9*Cp*50)
  return (1+aa0*aa0)/((1+aa*gx)**2+(gx-aa*(1-gx*gx))**2)
 for N,(w,V,i) in enumerate(blocks):
  k=len(w);ener[i:i+k]=w-N*f;number[i:i+k,i:i+k]=V.T@np.diag(N-np.arange(k))@V
  if N==0:continue
  e,W,l=blocks[N-1];B=np.zeros((len(e),k));j=np.arange(len(e));B[j,j]=np.sqrt(N-j);A=W.T@B@V;a[l:l+len(e),i:i+k]=A
  for src in range(k):
   for dst in range(len(e)):
    ff=w[src]-e[dst]; amp=np.sqrt(kap*response(ff))*A[dst,src];key=(src,dst);jumps.setdefault(key,[]).append((l+dst,i+src,amp));rates[i+src]+=amp*amp
 groups=[]
 for key,entries in jumps.items():
  v=np.array(entries);ds=v[:,0].astype(int);ss=v[:,1].astype(int);z=v[:,2];assert len(set(ds))==len(ds) and len(set(ss))==len(ss);groups.append((ds,ss,np.outer(z,z)))
 rho=np.zeros((2,d,d),complex);rho[0,0,0]=1;ix=base.index((1,1));rho[1,ix,ix]=1
 def diag(r):return np.real(np.einsum('aii->ai',r))
 def err(r):
  p=diag(r);return np.array([1-p[0,branch==0].sum(),1-p[1,branch==1].sum()])
 maxph=np.zeros(2);maxerr=np.zeros(2);bound=np.zeros(2);defect=0.;end=[]
 schedule=[(10.,eps*j/copies) for j in range(1,copies)]+[(600.-10*(copies-1),eps)]+[(10.,eps*j/copies) for j in range(copies-1,0,-1)]+[(159.155,0.)]
 for duration,drive in schedule:
  nt=round(duration/dt);step=duration/nt;assert step*rates.max()<1;D0=np.sqrt(1-step*rates);F=np.diag(2*np.pi*ener)+1j*drive*(a.T-a);w,V=eigh(F);K=(V*np.exp(-1j*w*step/2))@V.conj().T;Kc=K.conj().T;prev=np.sqrt(np.maximum(diag(rho)[:,tot==L].sum(axis=1),0));
  for i in range(nt):
   rho=conjugate(K,rho,Kc);B=rho*(D0[:,None]*D0[None,:]);
   for ds,ss,z in groups:B[:,ds[:,None],ds]+=step*rho[:,ss[:,None],ss]*z
   rho=conjugate(K,B,Kc);p=diag(rho);b=np.sqrt(np.maximum(p[:,tot==L].sum(axis=1),0));bound+=step*(b+prev)/2*abs(drive)*np.sqrt(L+1);prev=b;maxph=np.maximum(maxph,np.real(np.einsum('aij,ji->a',rho,number)));maxerr=np.maximum(maxerr,err(rho));defect=max(defect,float(np.max(abs(p.sum(axis=1)-1))))
  end.append(err(rho).tolist());print("segment",duration,"complete",flush=True)
 return dict(tone=tone,ramp_copies=copies,dimension=d,cutoff=L,levels=J,dt_ns=dt,drive_rad_per_ns=eps,max_sample_photons=maxph.tolist(),max_branch_error=maxerr.tolist(),pulse_end_branch_error=end[-2],tail_end_branch_error=end[-1],cutoff_residual_trapezoid=bound.tolist(),trace_defect=defect,max_rate_per_ns=float(rates.max()),scope='Local ramped finite adjacent RWA, isolated nominal filter conductance; grouped dressed jumps per logical branch pair, assumed Markov bath, first-order CPTP dissipative step; no connected quantum bath or cutoff/time certified residual.')
if __name__=='__main__':
 t,L,J=map(int,sys.argv[1:4]);dt=float(sys.argv[4]);K=int(sys.argv[5]);v=run(t,L,J,dt,K);(P/f'r10_fast_qnd_t{t}_L{L}_J{J}_dt{dt:g}_K{K}.json').write_text(json.dumps(v,indent=2));print(v,flush=True)
