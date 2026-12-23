#!/usr/bin/env python3
"""Non-certifying independent numerical sanity checks for new R06/R07 lemmas.
The exact proof is certify_R06_R07.py and the algebraic manuscript derivation.
"""
from pathlib import Path
import json, numpy as np
from scipy.sparse.linalg import eigsh
from ed_fci import onebody, fock_hamiltonian, band_chern

def main():
    twist_samples=[(0.,0.),(.4,1.2),(2.1,4.5)]
    diagnostics=[]
    for thx,thy in twist_samples:
        h=onebody(2,3,thx,thy)
        z=np.linalg.eigvalsh(h)
        gap_free=float(z[6]-z[5]);assert gap_free>1.99999999
        H=fock_hamiltonian(2,3,6,1/20,1/100,thx,thy)
        gs=np.sort(eigsh(H,k=2,which='SA',tol=1e-10,return_eigenvectors=False,maxiter=20000))
        gap=float(gs[1]-gs[0]); assert gap>1.819999
        diagnostics.append({'theta_x':thx,'theta_y':thy,'free_singleparticle_gap':gap_free,'interacting_ground_gap':gap})
    for Lx,Ly in [(3,3),(4,3),(4,4)]:
        for thx,thy in [(0.,0.),(.7,2.3),(2.9,5.2)]:
            z=np.linalg.eigvalsh(onebody(Lx,Ly,thx,thy))
            assert z[Lx*Ly]-z[Lx*Ly-1]>1.9999999
    result={'type':'NONCERTIFYING_DIAGNOSTICS','chern61':band_chern(),'samples':diagnostics,
            'band_gap_checks':9, 'status':'PASS'}
    assert abs(result['chern61']-1)<1e-10
    out=Path(__file__).resolve().parent.parent/'results'/'diagnostic_R06_R07.json'
    out.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
