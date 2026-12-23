"""Constructive capture certificate for the inherited one-sided nine-spin model.
Ideal electron collective rotations, reversible free hyperfine drift, gated target-only contact.
This is a linear-algebra model, not an RF pulse design or chemical operating prescription.
"""
import itertools,json,math,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.linalg import expm
root=Path(__file__).resolve().parents[1]
# T Cartesian spin basis |t_a>= (sigma_a tensor I)|S>, so common rotations act as SO(3).
pauli=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]).astype(complex)]
s=np.array([0,1,-1,0],complex)/np.sqrt(2)
W=np.column_stack([s]+[np.kron(a,np.eye(2))@s for a in pauli]);assert np.allclose(W.conj().T@W,np.eye(4))
# Orientation-preserving signed cyclic permutations: the 12 rotations of a tetrahedron.
G=[]
for cyc in range(3):
 C=np.roll(np.eye(3),cyc,axis=0)
 for signs in itertools.product([-1,1],repeat=3):
  if math.prod(signs)==1:G.append(np.diag(signs)@C)
assert len(G)==12
for a in range(3):
 assert np.allclose(sum(g[:,a] for g in G),0)
 for b in range(3):
  assert np.allclose(sum(np.outer(g[:,a],g[:,b]) for g in G),4*np.eye(3)*(a==b))
# Include one bare contact and one conjugated contact for each rotation.  Contact p=3/4 is synthetic.
p=F(3,4);alpha=F(1,2);m=13
sins=[F(1,4),F(3,4),F(1),F(3,4),F(1,4)]
records=[];cert_min=F(1)
for n,ss in enumerate(sins,1):
 j=F(2*n-1,2);d=2*n;w=(1-F(1,4*n*n))*ss
 c=min(1+12*(1-w),4*w);cert_min=min(cert_min,c)
 vals=np.arange(float(j),-float(j)-1,-1)
 Jz=np.diag(vals);Jp=np.zeros((d,d));
 for k in range(1,d):Jp[k-1,k]=math.sqrt(float(j*(j+1))-vals[k]*(vals[k]+1))
 J=[(Jp+Jp.T)/2,(Jp-Jp.T)/(2j),Jz] # Python 2j is imaginary literal
 H=sum(np.kron(np.kron(a,np.eye(2))/2,b) for a,b in zip(pauli,J));Z=np.kron(W,np.eye(d));H=Z.conj().T@H@Z
 PS=np.diag([1]*d+[0]*(3*d));Id=np.eye(4*d);U=expm(-1j*H*np.pi/3)
 assert np.linalg.norm(expm(-1j*H*8*np.pi)-Id,ord=2)<1e-12
 A=U.conj().T@PS@U;As=[PS]
 for g in G:
  R=np.kron(np.block([[np.ones((1,1)),np.zeros((1,3))],[np.zeros((3,1)),g]]),np.eye(d))
  As.append(R.conj().T@A@R)
 expected=np.diag([float(1+12*(1-w))]*d+[float(4*w)]*(3*d))
 residual=float(np.linalg.norm(sum(As)-expected,ord=2));assert residual<1e-12
 K=Id.astype(complex)
 for A in As: K=(Id-float(alpha)*A)@K
 norm=float(np.linalg.norm(K,2));y=1-norm**2
 # independently verify a trace ledger for each basis vector
 mass_resid=0.
 for v in Id.T:
  v=v.astype(complex);loss=0.
  for A in As:
   loss+=float(p)*float(np.vdot(A@v,A@v).real);v=(Id-float(alpha)*A)@v
  mass_resid=max(mass_resid,abs(loss+float(np.vdot(v,v).real)-1))
 records.append(dict(j=str(j),nuclear_dimension=d,full_sector_dimension=4*d,exact_twirl_floor=str(c),twirl_residual=residual,computed_cycle_capture_floor=y,ledger_error=mass_resid))
assert cert_min==F(3,4)
# exact conservative bound: sqrt(78)<9 => 1+alpha sqrt(78)<11/2.
# p*c/(11/2)^2 = 9/484.
eta=p*cert_min/F(121,4);assert eta==F(9,484)
cycles=0;res=F(1)
while res>F(1,1000000):res*=1-eta;cycles+=1
out=dict(scope='Ideal dimensionless target-only gated contact control; no losses outside contacts and no actual pulse realization. Full nine-equivalent-proton sectors. Local NumPy/SciPy basic linear algebra only.',group_order=len(G),contacts_per_cycle=m,free_drift_dimensionless_time='pi/3',recurrence='8pi',exact_projector_sum_floor=str(cert_min),exact_conservative_cycle_capture_floor=str(eta),conservative_cycle_capture_floor=float(eta),analytic_cycles_for_residual_1e_minus_6=cycles,computed_worst_cycle_capture_floor=min(r['computed_cycle_capture_floor'] for r in records),records=records,python=sys.version,numpy=np.__version__)
(root/'results/collective_capture_v15.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
