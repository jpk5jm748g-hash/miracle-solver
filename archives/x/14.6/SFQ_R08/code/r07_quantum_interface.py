"""Finite excitation-sector bath split cross-check. Units hbar=omega=1.
Numerical demonstration only; exact bright/dark rotation is proved in text.
"""
import numpy as np,json
from scipy.linalg import expm
from pathlib import Path
root=Path(__file__).resolve().parents[1];N=7;basis=[(n,m) for n in range(N+1) for m in range(N+1-n)];d=len(basis);idx={q:i for i,q in enumerate(basis)}
a=np.zeros((d,d));b=a.copy()
for i,(n,m) in enumerate(basis):
 if n:a[idx[n-1,m],i]=np.sqrt(n)
 if m:b[idx[n,m-1],i]=np.sqrt(m)
num=np.diag([n+m for n,m in basis]);frac=.25;ang=np.arcsin(np.sqrt(frac));U=expm(ang*(a.T@b-b.T@a));rot=U.T@(a+a.T)@U
# Fix sign by inspecting the explicit convention: U^T a U = cos a + sin b.
bright=np.sqrt(1-frac)*(a+a.T)+np.sqrt(frac)*(b+b.T)
assert np.linalg.norm(rot-bright,2)<1e-12
Hs=np.array([[0.,.04,.0],[.04,.7,.06],[0,.06,1.9]]);X=np.array([[0.,1.,.1],[1.,0.,.7],[.1,.7,0.]])
H0=np.kron(Hs,np.eye(d))+np.kron(np.eye(3),num)+.06*np.kron(X,a+a.T)
H1=np.kron(Hs,np.eye(d))+np.kron(np.eye(3),num)+.06*np.kron(X,bright)
rotall=np.kron(np.eye(3),U);rel=np.linalg.norm(H1-rotall.T@H0@rotall,2)
w=np.exp(-1.3*np.diag(num));bath=np.diag(w/w.sum());rho=np.kron(np.diag([1.,0.,0.]),bath)
# use direct explicit partial trace avoiding whitespace syntax ambiguities
red=lambda z:np.trace(z.reshape(3,d,3,d),axis1=1,axis2=3)
V0=expm(-1j*H0*2.7);V1=expm(-1j*H1*2.7);r0=red(V0@rho@V0.conj().T);r1=red(V1@rho@V1.conj().T)
trace_dist=.5*np.sum(np.linalg.svd(r0-r1,compute_uv=False));assert rel<1e-12 and trace_dist<1e-12
out={'scope':'Dimensionless projected two-oscillator example, exact rotation theorem separate; no Josephson bath calibration','max_total_excitation':N,'bath_dimension':d,'system_dimension':3,'coupling_split':frac,'rotation_residual_op_norm':float(rel),'reduced_state_trace_distance':float(trace_dist)}
(root/'data/r07_quantum_interface.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
