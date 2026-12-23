#!/usr/bin/env python3
"""Independent time-ordered finite-Fock T^3 Lindblad dephasing test.
A piecewise constant three-frequency pump is U(1)-covariant at every step;
we compare independently assembled time-ordered propagators.
"""
import numpy as np
from scipy.linalg import expm
from pathlib import Path
import json
K=5
A=np.zeros((K,K),complex)
for n in range(1,K):A[n-1,n]=np.sqrt(n)
Ad=A.conj().T; N=Ad@A; I=np.eye(K)
def dissipator(J):
    J2=J.conj().T@J
    return np.kron(J.conj(),J)-0.5*(np.kron(I,J2)+np.kron(J2.T,I))
Da=dissipator(A); Dc=dissipator(Ad); Dn=dissipator(N)
eta=0.05; T=2.; steps=24; dt=T/steps
rho=np.diag(np.array([.6,.25,.10,.04,.01],complex))
U0=np.eye(K*K,dtype=complex); Ue=U0.copy()
for r in range(steps):
    t=(r+.5)*dt
    gamma=0.47+0.08*np.cos(.73*t+.11)+0.055*np.cos(1.37*t+.47)+0.033*np.cos(2.13*t+.83)
    assert gamma>0
    H=(.72+.09*np.cos(.83*t))*N+.17*N@(N-I)
    L=-1j*(np.kron(I,H)-np.kron(H.T,I))+Da+gamma*Dc
    U0=expm(dt*L)@U0
    Ue=expm(dt*(L+2*eta*Dn))@Ue
vminus=(A@rho).reshape(-1,order='F')
vzero=(A@rho@Ad).reshape(-1,order='F')
err1=np.linalg.norm(Ue@vminus-np.exp(-eta*T)*U0@vminus)
err0=np.linalg.norm(Ue@vzero-U0@vzero)
state_err=np.linalg.norm(Ue@rho.reshape(-1,order='F')-U0@rho.reshape(-1,order='F'))
assert max(err1,err0,state_err)<1e-11
out={'three_frequencies':[.73,1.37,2.13], 'piecewise_steps':steps,'time':T,'dephasing_eps':eta,
'charged_q_minus1_operator_error':float(err1),'number_sector_operator_error':float(err0),
'number_sector_state_error':float(state_err)}
base=Path(__file__).resolve().parent
(base/'results'/'v4_t3_fock.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
