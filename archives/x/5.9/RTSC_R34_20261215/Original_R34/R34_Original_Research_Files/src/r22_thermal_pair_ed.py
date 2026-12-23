#!/usr/bin/env python3
"""Canonical 300 K exact diagonalization for the SAME two-site physical Holstein sector.
Finite-phonon truncation and omitted Gibbs weight bound are explicit.
No symmetry-breaking source and no bulk inference.
"""
import json,math
import numpy as np
from scipy.sparse import eye,diags,kron
from scipy.sparse.linalg import eigsh
from pathlib import Path
from r22_full_phonon_ed import electronic,oscillator,OMEGA0,G0,T0,TVAC,UIND
from scipy.constants import Boltzmann, elementary_charge
THETA=Boltzmann/elementary_charge * 300

def test(ncut=12,k=60):
    Q0,Q1,Nb=oscillator(ncut,OMEGA0)
    Hel,n0,n1,_=electronic(1,1,T0)
    idph=eye(ncut*ncut,format='csr')
    H=kron(Hel,idph,format='csr')+kron(eye(4,format='csr'),OMEGA0*Nb,format='csr')
    H+=G0*kron(diags(n0,format='csr'),Q0,format='csr')
    H+=G0*kron(diags(n1,format='csr'),Q1,format='csr')
    E, Y=eigsh(H,k=k,which='SA',tol=1e-10,maxiter=15000)
    ord=np.argsort(E);E=E[ord];Y=Y[:,ord]
    w=np.exp(-(E-E[0])/THETA)
    denom=w.sum()
    # rho_e in electron 4-d basis, using sparse low spectrum
    yy=Y.reshape((4,ncut*ncut,k))
    rho=np.einsum('apk,bpk,k->ab',yy,yy,w,optimize=True)/denom
    P=np.array([[rho[0,0],rho[0,3]],[rho[3,0],rho[3,3]]])
    eig=np.linalg.eigvalsh(P)
    Z_tail_ub=(4*ncut*ncut-k)*math.exp(-(E[-1]-E[0])/THETA)
    # thermodynamic trace omitted / known: upper bound on relative probability
    bound=Z_tail_ub/denom
    # finite-dimensional electron projected model, Hamiltonian from full LF P compression
    Hp=Hel.toarray()
    Hp[0,3]=Hp[3,0]=0 # already zero in bare nearest hopping
    Hp[0,1]=Hp[1,0]=Hp[0,2]=Hp[2,0]=Hp[1,3]=Hp[3,1]=Hp[2,3]=Hp[3,2]=-TVAC
    Hp-=UIND*np.diag(n0*n0+n1*n1)
    Ep, Vp=np.linalg.eigh(Hp)
    wp=np.exp(-(Ep-Ep[0])/THETA)
    rp=(Vp*wp)@Vp.T/wp.sum()
    Pp=np.array([[rp[0,0],rp[0,3]],[rp[3,0],rp[3,3]]])
    ans=dict(ncut=ncut,number_of_eigenpairs=k,T_K=300,theta_eV=THETA,
      exact_E0_eV=float(E[0]),exact_pair_density_matrix=P.tolist(),exact_pair_max_eigen=float(eig[-1]),
      projected_pair_density_matrix=Pp.tolist(),projected_pair_max_eigen=float(np.linalg.eigvalsh(Pp)[-1]),
      thermal_omitted_probability_upper_bound=float(bound),
      pair_matrix_difference_spectral_norm=float(np.linalg.norm(P-Pp,2)),
      note='300K canonical 1↑1↓ finite dimer; not spontaneous superconductivity or a thermodynamic limit')
    print(json.dumps(ans))
    return ans

if __name__=='__main__':
    data=[test(n,k) for (n,k) in [(10,45),(12,55),(14,65),(16,70),(18,75)]]
    (Path(__file__).resolve().parent.parent/'results'/'r22_canonical_300K_pair.json').write_text(json.dumps({'data':data},indent=2))
