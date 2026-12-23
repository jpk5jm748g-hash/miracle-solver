"""Joint projected non-RWA + local noise, plus infinite-H residual diagnostic.
Local phenomenological lowering and number dephasing are assumptions, not calibration.
No specialized solver or hardware; NumPy/SciPy finite algebra.
"""
from pathlib import Path
import json, csv, math, numpy as np, scipy
from scipy.constants import e,h,hbar
from scipy.linalg import eigh
P=Path(__file__).resolve().parents[1]; DATA=P/'data'
c=json.loads((DATA/'r09_bus_certificate.json').read_text())
C=np.array(c['C_matrix_fF'])*1e-15; K=np.linalg.inv(C); ec=c['E_C_GHz']; ej=c['E_J_GHz']; fb=c['bus_GHz']; T=60.; qb=np.sqrt(hbar*2*np.pi*fb*1e9/(2*K[2,2])); r=c['direct_r_MHz']/1000; f0=c['qubit_GHz']; phase=-np.exp(-2j*np.pi*(r-f0)*T)
T1=50000.; Tphi=100000.; N=24

def kron3(a,b,c):return np.kron(np.kron(a,b),c)
# finite charge eigenvectors embedded into full charge space extended by 1 on both sides
n=np.arange(-N,N+1); Hloc=np.diag(4*ec*n*n)-ej/2*(np.eye(2*N+1,k=1)+np.eye(2*N+1,k=-1)); es,V=eigh(Hloc); es0=es[0]
if (V.T@np.diag(n)@V)[0,1]<0: V[:,1]*=-1
Vx=np.zeros((2*N+3,2*N+1));Vx[1:-1]=V
ne=np.arange(-N-1,N+2); Hext=np.diag(4*ec*ne*ne-es0)-ej/2*(np.eye(2*N+3,k=1)+np.eye(2*N+3,k=-1))
# scale charges by e; all frequencies in GHz
qext=np.diag(2*ne); qbus_scale=qb/e; scale=K*e*e/(h*1e9)

def build(l):
 I=np.eye(l); W=Vx[:,:l]; hloc=W.T@Hext@W; q=W.T@qext@W; a=np.diag(np.sqrt(np.arange(1,l)),1); b=qbus_scale*(a+a.T); hb=np.diag(np.arange(l)*fb)
 H=kron3(hloc,I,I)+kron3(I,hloc,I)+kron3(I,I,hb)+scale[0,1]*kron3(q,q,I)+scale[0,2]*kron3(q,I,b)+scale[1,2]*kron3(I,q,b)
 return H,W

def residual_gram(l,H,W):
 # each local basis completed orthogonally (including raw charge boundary vectors)
 Z=np.column_stack([Vx[:,l:],np.eye(2*N+3)[:,[0,-1]]]); assert np.max(abs(W.T@Z))<1e-12
 B=np.eye(l+1)[:,:l]; Bq=np.eye(l+1)[:,l:]; a=np.diag(np.sqrt(np.arange(1,l+1)),1); hb=np.diag(np.arange(l+1)*fb); qbmat=qbus_scale*(a+a.T)
 # Operators mapping domain basis into each orthogonal output sector.
 def proj(X,Y,Op):return Y.T@Op@X
 ws=[W,W,B]; compl=[Z,Z,Bq]; ops=[[np.eye(2*N+3),Hext,qext],[np.eye(2*N+3),Hext,qext],[np.eye(l+1),hb,qbmat]]
 terms=[(1,(1,0,0)),(1,(0,1,0)),(1,(0,0,1)),(scale[0,1],(2,2,0)),(scale[0,2],(2,0,2)),(scale[1,2],(0,2,2))]
 gram=np.zeros_like(H)
 for mask in range(1,8):
  chosen=[compl[j] if mask>>j&1 else ws[j] for j in range(3)]
  mats=[[proj(ws[j],chosen[j],op) for op in ops[j]] for j in range(3)]
  # identity off-block is exactly zero
  for j in range(3):
   if mask>>j&1: mats[j][0][:]=0
  R=sum(v*kron3(*[mats[j][i] for j,i in enumerate(ind)]) for v,ind in terms)
  gram+=R.T@R
 return gram

def unitary_and_residual(l):
 H,W=build(l); f,U=eigh(H); ix=l*l; psi=U[[0,ix],:].T; F=U@(np.exp(-2j*np.pi*f*T)[:,None]*psi); A=F.reshape(l,l,l,2); Fe=float(np.sum(abs(A[:,0,:,0]+phase*A[:,1,:,1])**2)/4)
 gram=residual_gram(l,H,W); G=U.T@gram@U; df=(f[:,None]-f[None,:])*T; Av=G*np.exp(1j*np.pi*df)*np.sinc(df)
 residuals=[float(np.sqrt(max(0,(psi[:,j].conj()@Av@psi[:,j]).real))) for j in range(2)]
 # Bound for the entangled input: RMS of the two branches (orthogonal reference).
 amp_bound=2*np.pi*T*np.sqrt(np.mean(np.square(residuals)))
 return H,f,U,Fe,amp_bound,residuals

def channel_ops(l,dt):
 eta=np.exp(-dt/T1)
 out=[]
 for k in range(l):
  op=np.zeros((l,l))
  for n in range(k,l):op[n-k,n]=math.sqrt(math.comb(n,k)*(1-eta)**k*eta**(n-k))
  out.append(op)
 assert np.max(abs(sum(o.T@o for o in out)-np.eye(l)))<1e-12
 return out,np.exp(-dt/Tphi*(np.arange(l)[:,None]-np.arange(l)[None,:])**2)

def local_noise(rho,l,axis,dt,ops):
 # tensor axes reference,S,M,B followed by bra equivalents
 dims=[2,l,l,l]; k=axis+1; order=[k,k+4]+[j for j in range(8) if j not in [k,k+4]]
 x=rho.reshape(dims+dims).transpose(order).reshape(l,l,-1)
 ks,deph=ops
 x=sum(np.einsum('ij,jkx,lk->ilx',a,x,a,optimize=True) for a in ks)*deph[:,:,None]
 return x.reshape([l,l]+[(dims+dims)[j] for j in order[2:]]).transpose(np.argsort(order)).reshape(rho.shape)

def split(l,f,U,steps):
 d=l**3; dt=T/steps; uh=(U*np.exp(-1j*np.pi*f*dt))@U.T
 # reference untouched
 u=np.kron(np.eye(2),uh); udag=u.conj().T
 psi=np.zeros(2*d,complex); psi[[0,d+l*l]]=1/np.sqrt(2); rho=np.outer(psi,psi.conj()); ops=channel_ops(l,dt)
 for _ in range(steps):
  rho=u@rho@udag
  for j in range(3):rho=local_noise(rho,l,j,dt,ops)
  rho=u@rho@udag
 # target projector: |0_R0_M> + conj(phase)|1_R1_M> with discarded S,B
 vec=[]
 for s in range(l):
  for b in range(l):
   p=np.zeros(2*d,complex);p[s*l*l+b]=1/np.sqrt(2);p[d+s*l*l+l+b]=phase.conjugate()/np.sqrt(2);vec.append(p)
 E=np.array(vec).T
 return dict(steps=steps,Fe=float(np.trace(E.conj().T@rho@E).real),trace_residual=float(abs(np.trace(rho)-1)),min_eig=float(np.linalg.eigvalsh((rho+rho.conj().T)/2)[0]))

rows=[]; result=[]
for l in (3,4,5,6,8):
 H,f,U,Fe,amp,res=unitary_and_residual(l)
 noise_bound=3*T*((l-1)/T1+(l-1)**2/(2*Tphi))
 result.append(dict(levels=l,dimension=l**3,unitary_Fe=Fe,infinite_residual_RMS_GHz=res,unitary_residual_bound_diagnostic=amp,finite_noise_probability_bound=noise_bound,finite_joint_lower_diagnostic=max(0,Fe-noise_bound)))
 if l in (3,4):
  for steps in (256,512):rows.append(dict(levels=l,**split(l,f,U,steps)))
 print(result[-1],flush=True)
with (DATA/'r10_joint_open.csv').open('w') as w:
 z=csv.DictWriter(w,fieldnames=list(rows[0]));z.writeheader();z.writerows(rows)
out=dict(scope='Phenomenological finite-level loss and dephasing on local eigenstate ladders. Numerical convergence and residual diagnostics, not rigorous floating-point enclosures, no physical device or EM verification.',numpy=np.__version__,scipy=scipy.__version__,T_ns=T,T1_ns=T1,Tphi_ns=Tphi,cutoff=N,diagnostics=result,split=rows)
(DATA/'r10_joint_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
