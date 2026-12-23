"""Finite-cutoff Lindblad adjoint; optimize pump density for a fixed pulse with signal AND pump decay.
Generic synthetic model, local SciPy; no material extraction. Rates in angular radians/us.
"""
from pathlib import Path
import math,json
import numpy as np
from scipy.sparse import csr_matrix,eye,kron,diags
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import eigh
R=Path(__file__).resolve().parents[1]
def run(M,T_ns):
    d=M+1; I=eye(d,format='csr'); I2=eye(2,format='csr'); I3=eye(3,format='csr');
    def unit(j,k,n): return csr_matrix(([1.],([j],[k])),shape=(n,n))
    a=diags(np.sqrt(np.arange(1,d)),1,shape=(d,d),format='csr'); g=2*math.pi*.10212; loss=2*math.pi*.1; kp=2*math.pi*.2
    H=g*kron(I2,kron(unit(2,1,3),a)+kron(unit(1,2,3),a.T),format='csr')
    Ls=[math.sqrt(2*loss)*kron(I2,kron(unit(0,j,3),I),format='csr') for j in [1,2]]+[math.sqrt(kp)*kron(I2,kron(I3,a),format='csr')]
    # adjoint generator acts on observables, column-major vectorization.
    D=6*d; ID=eye(D,format='csr'); L=1j*(kron(ID,H)-kron(H.T,ID))
    for A in Ls:
        C=A.T.conj()@A; L=L+kron(A.T,A.T.conj())-.5*(kron(ID,C)+kron(C.T,ID))
    # target reference-output Bell state with relative -i as in resonant swap
    O=.5*(kron(unit(0,0,2),kron(unit(0,0,3)+unit(1,1,3),I))+kron(unit(1,1,2),kron(unit(2,2,3),I)) + 1j*kron(unit(0,1,2),kron(unit(0,2,3),I))-1j*kron(unit(1,0,2),kron(unit(2,0,3),I)))
    V=np.zeros((D,d),complex); V[:d]=np.eye(d)/np.sqrt(2); V[4*d:5*d]=np.eye(d)/np.sqrt(2)
    t=T_ns/1000; back=expm_multiply(L*t,O.toarray().reshape(-1,order='F'),traceA=L.diagonal().sum()*t).reshape((D,D),order='F'); B=V.conj().T@back@V
    herm=np.max(abs(B-B.conj().T)); ev,v=eigh((B+B.conj().T)/2); assert herm<1e-9 and ev[0]>-1e-9 and ev[-1]<1+1e-9
    return {'M':M,'T_ns':T_ns,'F_fixed_time_optimal_pump':float(ev[-1]),'mean_pump':float(np.arange(d)@(abs(v[:,-1])**2)),'effect_min_eigenvalue':float(ev[0]),'effect_hermiticity_error':float(herm),'pump_decay_MHz':.2,'signal_amplitude_loss_MHz':.1}
rows=[run(20,t) for t in [300,400,500,600,700]]; (R/'data/pump_damped_v7.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(rows,indent=2))
