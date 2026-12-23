#!/usr/bin/env python3
"""Independent float-matrix convention check (NOT an exact proof step)."""
import numpy as np
from ed_fci import fock_hamiltonian
from certify_R04_parity_flow import rational_y_flux_integer_matrix

for a,b in ((1,6),(3,16),(4,21),(1,5)):
    A,B,D=rational_y_flux_integer_matrix(a,b)
    Hrat=(np.asarray(A,float)+1j*np.asarray(B,float))/(2*D)
    Hnum=fock_hamiltonian(2,3,2,2,1,theta_y=2*np.arctan(a/b)).toarray()
    assert np.max(np.abs(Hrat-Hnum))<1e-13
    assert np.max(np.abs(Hrat-Hrat.conj().T))<1e-14
print('PASS: 4 rational-phase exact CAR matrices vs independent numeric Fock builder')
