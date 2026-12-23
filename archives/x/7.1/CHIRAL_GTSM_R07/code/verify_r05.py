"""R05 nonsecular finite boundary-driven many-body existence certificate.
All coefficients in generator G=400 L are Gaussian integers. Local reservoir
occupations are energy-independent; this is NOT a finite-temperature continuum
Fermi reservoir or a molecular prediction. The two-state vibration is truncated.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt
import json,platform
import numpy as np
import scipy
from scipy import sparse as sp
from scipy.sparse.linalg import gmres
from scipy.linalg import solve_continuous_lyapunov
ROOT=Path(__file__).resolve().parents[1]; D=64; d=6; B=2; K=D*B
I=lambda n:sp.eye(n,format='csr',dtype=complex)
S=sp.csr_matrix
kron=lambda a,b:sp.kron(a,b,format='csr')
SX=np.array([[0,1],[1,0]],complex); SY=np.array([[0,-1j],[1j,0]]); SZ=np.diag([1,-1]); Pauli=[SX,SY,SZ]
def cmat(i):
 r=[];c=[];v=[]
 for b in range(D):
  if (b>>i)&1:r.append(b^(1<<i));c.append(b);v.append((-1)**((b&((1<<i)-1)).bit_count()))
 return sp.csr_matrix((np.array(v,dtype=complex),(r,c)),shape=(D,D))
cs=[kron(cmat(i),I(B)) for i in range(d)]; Ns=[c.getH()@c for c in cs]
h=np.zeros((d,d),complex)
for j,e in enumerate([0,30,-20]):h[2*j:2*j+2,2*j:2*j+2]=e*np.eye(2)
for a,b,t,l,s in [(0,1,100,50,SX),(0,2,70,40,SY),(1,2,90,60,SZ)]:
 z=t*np.eye(2)+1j*l*s;h[2*a:2*a+2,2*b:2*b+2]=z;h[2*b:2*b+2,2*a:2*a+2]=z.conj().T
Hbase=sum((h[i,j]*(cs[i].getH()@cs[j]) for i in range(d) for j in range(d) if h[i,j]!=0),sp.csr_matrix((K,K),dtype=complex))
Hbase+=70*kron(I(D),S(np.diag([0,1])))
# column-major vectorization, restrict to electronic charge-diagonal operators
charges=np.repeat([k.bit_count() for k in range(D)],B)
idx=np.flatnonzero((charges[:,None]==charges[None,:]).ravel(order='F')); pos=np.full(K*K,-1,int);pos[idx]=np.arange(len(idx)); diag=pos[np.arange(K)*(K+1)]; n=len(idx)
assert n==3696
Id=I(K)
def diss2(c): # 2 D[c] exactly, Gaussian integer coefficients
 q=c.getH()@c
 return 2*kron(c.conjugate(),c)-kron(Id,q)-kron(q.T,Id)
G=sp.csr_matrix((K*K,K*K),dtype=complex)
for i,c in enumerate(cs):
 f=52 if i<2 else 48
 G+=2*f*diss2(c.getH())+2*(100-f)*diss2(c)
for p in Pauli:G+=50*diss2(kron(I(D),S(p))) # 400*(1/4)*D[p]
G=G[idx,:][:,idx].tocsr()
# Trace and identity vector in the charge-neutral sector
tr=np.zeros(n);tr[diag]=1;rhoI=tr/K
# Exact integral spin drain observable in units hbar/2 per model time.
Obs=sum((cs[i].getH()@cs[i+1]+cs[i+1].getH()@cs[i] for i in (2,4)),sp.csr_matrix((K,K),dtype=complex)); ov=Obs.toarray().T.ravel(order='F')[idx]
Charge=(sum(Ns[2:],sp.csr_matrix((K,K),dtype=complex))).toarray().T.ravel(order='F')[idx]
Qscale=10**13; lam=Q(13,25) # coercivity 1-4*d*.02=.52

def split_integer(A):
 ar=np.rint(A.data.real).astype(np.int64); ai=np.rint(A.data.imag).astype(np.int64)
 assert np.array_equal(A.data,ar+1j*ai)
 return sp.csr_matrix((ar,A.indices,A.indptr),shape=A.shape),sp.csr_matrix((ai,A.indices,A.indptr),shape=A.shape)
def ceilnorm(a,b):
 z=sum(int(x)*int(x) for x in a)+sum(int(x)*int(x) for x in b); k=isqrt(z);return k+(k*k<z)
def cert(A,x):
 # Round Hermitian and trace-normalize exactly; verify residual on exact lattice.
 rr=np.zeros(K*K,complex);rr[idx]=x;rr=rr.reshape((K,K),order='F');rr=(rr+rr.conj().T)/2
 r=np.rint(rr.real.ravel(order='F')[idx]*Qscale).astype(np.int64); im=np.rint(rr.imag.ravel(order='F')[idx]*Qscale).astype(np.int64)
 r[diag[0]]+=Qscale-int(r[diag].sum());assert int(r[diag].sum())==Qscale and np.all(im[diag]==0)
 ar,ai=split_integer(A)
 # Prove no int64 overflow in sparse matvec by absolute row sum times max component.
 rowbound=max(int(np.max(np.asarray(abs(ar).sum(axis=1)))),int(np.max(np.asarray(abs(ai).sum(axis=1)))))
 assert 2*rowbound*max(int(np.max(abs(r))),int(np.max(abs(im))))<2**63
 re=ar@r-ai@im; ie=ar@im+ai@r
 res=Q(ceilnorm(re,ie),400*Qscale);err=res/lam
 # Obs has Gaussian integer entries, norm_F <= 2*sqrt(128) < 23.
 assert np.linalg.norm(ov)<=23
 vo=np.rint(ov.real).astype(np.int64);vi=np.rint(ov.imag).astype(np.int64);assert np.array_equal(ov,vo+1j*vi)
 spin=Q(sum(int(a)*int(b)-int(c)*int(e) for a,b,c,e in zip(vo,r,vi,im)),Qscale)
 lo,hi=spin-23*err,spin+23*err
 # Drain charge observable has operator norm <=4, hence Hilbert-Schmidt norm <46.
 cv=np.rint(Charge.real).astype(np.int64);assert np.array_equal(Charge,cv)
 charge=Q(sum(int(a)*int(b) for a,b in zip(cv,r)),Qscale)-Q(48,25)
 cl,ch=charge-46*err,charge+46*err
 assert cl>0 and hi<0
 return dict(charge_interval=[float(cl),float(ch)],polarization_interval=[float(lo/cl),float(hi/ch)],charge_lo=str(cl),charge_hi=str(ch),residual_upper=str(res),state_error_upper=str(err),spin_center=str(spin),spin_lo=str(lo),spin_hi=str(hi),spin_interval=[float(lo),float(hi)],frobenius_residual_upper=float(res),rounded_real=r.tolist(),rounded_imag=im.tolist())
def run(U,g):
 H=Hbase.copy()+U*sum((Ns[i]@Ns[i+1] for i in (0,2,4)),sp.csr_matrix((K,K),dtype=complex))+g*((Ns[0]+Ns[1])@kron(I(D),S(SX)))
 assert (H-H.getH()).nnz==0
 A=G+(-4j*(kron(Id,H)-kron(H.T,Id)))[idx,:][:,idx]
 A=A.tocsr();assert np.max(abs(np.asarray(tr@A)))==0
 L=A/400
 # Add trace rank-one only implicitly (no dense matrix); invertible on full sector.
 from scipy.sparse.linalg import LinearOperator
 op=LinearOperator((n,n),matvec=lambda v:L@v+rhoI*(tr@v),dtype=complex)
 x,info=gmres(op,rhoI,rtol=2e-13,atol=0.,restart=100,maxiter=150)
 assert info==0,(U,g,info)
 out=cert(A,x); out.update(U=U/100,g=g/100,dimension=n,trace_error=abs(tr@x-1),drain_charge_flux=float((Charge@x).real-4*.48))
 # Preserve exact rounded candidate to independently repeat the sparse integer certificate.
 r=out.pop('rounded_real');i=out.pop('rounded_imag');np.savez_compressed(ROOT/'verification'/f'r05_state_U{U}_g{g}.npz',real=np.array(r,dtype=np.int64),imag=np.array(i,dtype=np.int64),scale=Qscale)
 assert out['spin_interval'][1]<0, out['spin_interval']
 print({k:v for k,v in out.items()},flush=True);return out
if __name__=='__main__':
 out=[run(U,g) for U,g in [(0,0),(30,0),(30,25)]]
 f=np.diag([.52,.52,.48,.48,.48,.48]);C=solve_continuous_lyapunov(-1j*h/100-np.eye(6)/2,-f)
 direct=float((C[2,3]+C[3,2]+C[4,5]+C[5,4]).real)
 assert out[0]['spin_interval'][0]<=direct<=out[0]['spin_interval'][1]
 record=dict(model='finite charge-conserving Lindblad boundary drive, flat occupations, 2-state vibrational reset',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,hilbert_dimension=K,liouville_dimension=n,coercivity=str(lam),cases=out,quasifree_crosscheck=direct)
 (ROOT/'verification'/'r05_nonsecular.json').write_text(json.dumps(record,indent=2)+'\n')
