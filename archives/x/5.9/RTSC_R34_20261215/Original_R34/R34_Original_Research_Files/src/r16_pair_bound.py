#!/usr/bin/env python3
"""R16: exact R15 canonical pair-density matrix, normalized stiffness bound.
Correctly finite-volume; no inferred bulk superconductivity.
"""
import sys, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
import r15_exact_ed as old

def pair_observables(nph=3, coupling=.055):
    H,J,J2,Q,R=old.matrices(0.0,dim_ph=nph,g=coupling)
    E,V=eigh(H,check_finite=False,driver='evr')
    p,F=old.thermal(E)
    N=old.L
    V4=V.reshape(N,N,nph,len(E))
    A=np.stack([V4[i,i,:,:] for i in range(N)],axis=0)
    # PSD P_ij=<b_i^dagger b_j>, conjugate orientation is immaterial for eigenvalues
    P=np.einsum('ipm,jpm,m->ij',A.conj(),A,p,optimize=True)
    w=np.linalg.eigvalsh(P)
    dia,para,Fcurv=old.curvature(E,V,J,J2,p)
    theta_curv=Fcurv/(2*math.pi)**2
    n_e=2; volume=8; Lx=2; tx=.042
    D_twist=Lx*Lx/volume * theta_curv
    D_bound=2*tx*n_e/volume
    return dict(nph=nph,g_eV=coupling,T_K=300,electron_count=n_e,physical_cells=volume,orbital_count=N,
        eigen_pair_max=float(w[-1]),pair_trace=float(w.sum()),pair_order_eigen_per_orbital=float(w[-1]/N),
        PSD_negative_eigen_min=float(w[0]),pair_rank_numerical=int(np.count_nonzero(w>1.e-13)),
        exact_fermion_number_bound=1,
        total_flux_phi_curvature_eV=float(Fcurv),
        theta_curvature_eV=float(theta_curv),
        helicity_per_cell_eV=float(D_twist),
        fsum_diamagnetic_upper_bound_eV=float(D_bound),
        bound_ratio=float(D_twist/D_bound),
        eigen_pair_spectrum_desc=[float(x) for x in w[::-1]],
        note='Eigenvalues of exact on-orbital pair density matrix in Nup=Ndown=1 sector, not ODLRO; helicity is ring-twist diagnostic not transverse Meissner.'
        )
if __name__=='__main__':
    rows=[pair_observables(nph,.055) for nph in [3,4,5,6]]+[pair_observables(3,0.)]
    out=ROOT/'results/r16_pair_bound.json';out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(rows,indent=2))
    for row in rows:
        print({k:row[k] for k in ['nph','g_eV','eigen_pair_max','pair_trace','pair_order_eigen_per_orbital','total_flux_phi_curvature_eV','helicity_per_cell_eV','fsum_diamagnetic_upper_bound_eV','bound_ratio']},flush=True)
