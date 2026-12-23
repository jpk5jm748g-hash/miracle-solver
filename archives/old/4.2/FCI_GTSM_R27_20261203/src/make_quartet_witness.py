#!/usr/bin/env python3
"""Generate a compact quantized FULL eigenbasis. This is only a witness generator.
The separate verifier uses no floating eigensolver; it checks all statements in Z.
"""
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from ed_fci import fock_hamiltonian
root=Path(__file__).resolve().parent.parent
H=fock_hamiltonian(3,3,3,2,1).toarray()
w,Q=eigh(H)
S=3_000_000
QR=np.rint(Q.real*S).astype(np.int32)
QI=np.rint(Q.imag*S).astype(np.int32)
path=root/'results/quartet_integer_witness.npz'
np.savez_compressed(path,QR=QR,QI=QI,scale=np.array([S],np.int64))
print('WITNESS',path.name,'scale',S,'shape',QR.shape,'numerical low levels',w[:5])
