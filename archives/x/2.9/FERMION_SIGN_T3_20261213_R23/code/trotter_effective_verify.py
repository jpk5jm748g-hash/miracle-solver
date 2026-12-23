#!/usr/bin/env python3
"""Independent small-Fock benchmark of effective-Hamiltonian Strang bound."""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,expm
from finite_density_ring_array import ring_data

def main():
 beta=.9;M=12;dt=beta/M;w=4;k=1
 U=np.array([1.2,.7,1.5,.9]);v=np.array([.1,-.13,.03,0.]);J=.071
 data=ring_data(w,k,.73,1,beta,M,U,v)
 d=data['dim'];basisN=data['K'].shape[0]
 Kh=np.kron(data['K'],np.eye(basisN))+np.kron(np.eye(basisN),data['K'])
 Kfull=np.kron(Kh,np.eye(d))+np.kron(np.eye(d),Kh)
 Vlocal=data['locV'][:,None]+data['locV'][None,:]
 Vcoupling=J*np.einsum('ix,jx->ij',data['m'],data['m'])
 V=(Vlocal+Vcoupling).ravel()
 H=Kfull+np.diag(V)
 # exact quantum trace via Hermitian diagonalization
 evalH=eigh(H,eigvals_only=True)
 Z=float(np.sum(np.exp(-beta*evalH)))
 Q=expm(-dt*Kfull)
 S=np.exp(-dt*V[:,None]/2)*Q*np.exp(-dt*V[None,:]/2)
 eigS=eigh(S,eigvals_only=True)
 eigS=np.maximum(eigS,1e-16)
 HM_eigs=-np.log(eigS)/dt
 # log S in its eigenbasis for operator-norm test
 vals,vec=eigh(S)
 Heff=-(vec*np.log(vals)/dt)@vec.T
 diff_norm=float(np.max(np.abs(eigh(Heff-H,eigvals_only=True))))
 c=float(np.max(np.abs(eigh(Kfull,eigvals_only=True))) + np.max(np.abs(V)))
 bound=float(dt*dt*c**3*np.exp(2*dt*c)/3)
 ZM=float(np.sum(np.exp(-beta*HM_eigs)))
 trace_bound=beta*bound
 trace_error=float(abs(np.log(ZM/Z)))
 assert diff_norm <= bound +1e-11
 assert trace_error <= trace_bound +1e-11
 result={'dimension':int(d*d),'M':M,'beta':beta,'c':c,'delta':dt,'effective_H_error_norm':diff_norm,
         'proved_norm_bound':bound,'Z_full':Z,'Z_strang':ZM,'log_trace_error':trace_error,
         'proved_log_trace_bound':trace_bound,'pass':True}
 Path('results/trotter_effective_validation.json').write_text(json.dumps(result,indent=2))
 print(json.dumps(result,indent=2))
if __name__=='__main__':main()
