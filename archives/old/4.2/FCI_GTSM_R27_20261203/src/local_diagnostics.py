#!/usr/bin/env python3
"""Finite-volume local distinguishability: numerical diagnostic, not proof of a phase."""
import json
import numpy as np
from scipy.linalg import eigh
from pathlib import Path
from ed_fci import fock_hamiltonian
ROOT=Path(__file__).resolve().parents[1]

def main():
    H,states,h=fock_hamiltonian(3,3,3,2.,1.,return_aux=True)
    es,vs=eigh(H.toarray(),subset_by_index=(0,6),driver='evr')
    P=vs[:,:4]
    defects=[];spectra=[]
    for r in range(9):
        site_n=np.array([((s>>(2*r))&1)+((s>>(2*r+1))&1) for s in states],dtype=float)
        A=P.conj().T@(site_n[:,None]*P)
        w=np.linalg.eigvalsh(A)
        defect=np.linalg.norm(A-np.trace(A)/4*np.eye(4),2)
        spectra.append(w.tolist())
        defects.append(float(defect))
    out={'Lx':3,'Ly':3,'N':3,'U':2.,'V':1.,'dimension':len(states),
         'eigenvalues_low':es.tolist(),'ground_rank_numerical':4,
         'ground_width_numerical':float(es[3]-es[0]),
         'gap_4_numerical':float(es[4]-es[3]),
         'compressed_site_density_spectra':spectra,
         'site_density_scalar_defects':defects,
         'basis_orthogonality_error':float(np.linalg.norm(P.conj().T@P-np.eye(4),2)),
         'residuals':np.linalg.norm(H@vs-vs*es[None,:],axis=0).tolist(),
         'local_indistinguishability_certified_thermodynamic':False}
    (ROOT/'results/local_3x3.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps({k:v for k,v in out.items() if k in ('ground_rank_numerical','ground_width_numerical','gap_4_numerical','site_density_scalar_defects')},indent=2))
if __name__=='__main__':main()
