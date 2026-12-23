#!/usr/bin/env python3
"""Finite-T ED cross-check: actual projected Gibbs matrices for Holstein-Hubbard
2-site dimer. Independent from R25 theorem; finite-cutoff only (no continuum claim)."""
from pathlib import Path
import math,json
import numpy as np
from scipy.sparse import coo_matrix,eye,kron,diags,csr_matrix
from scipy.sparse.linalg import eigsh
from scipy.constants import Boltzmann,elementary_charge
from r22_full_phonon_ed import electronic
ROOT=Path(__file__).resolve().parent.parent
THETA=Boltzmann*300/elementary_charge
G=.32;OM=.3;T=.504

def do(m,kreq=70):
    states=[(i,j) for s in range(m) for i in range(s+1) for j in [s-i]]
    b=len(states);idx={v:i for i,v in enumerate(states)}
    Ns=np.array([i+j for i,j in states])
    bop=[]
    for r in (0,1):
        I=[];J=[];D=[]
        for ni,(i,j) in enumerate(states):
            v=[i,j]
            if sum(v)+1<m:
                v[r]+=1; nj=idx[tuple(v)];h=math.sqrt(v[r]);I.extend([ni,nj]);J.extend([nj,ni]);D.extend([h,h])
        bop.append(coo_matrix((D,(I,J)),shape=(b,b)).tocsr())
    Hel,n0,n1,_=electronic(1,1,T)
    H=kron(Hel,eye(b,format='csr'),format='csr')+OM*kron(eye(4,format='csr'),diags(Ns.astype(float),format='csr'),format='csr')
    for v,br in ((n0,bop[0]),(n1,bop[1])):H+=G*kron(diags(v,format='csr'),br,format='csr')
    D=H.shape[0];k=min(D-2,kreq)
    if D<=70:
        vals,vec=np.linalg.eigh(H.toarray())
        k=D
    else:
        vals,vec=eigsh(H,k=k,which='SA',tol=8e-12,maxiter=40000)
        order=np.argsort(vals);vals=vals[order];vec=vec[:,order]
    weights=np.exp(-(vals-vals[0])/THETA)
    Z=float(np.sum(weights))
    # Upper bound on missing finite-matrix levels (exact if eigenvalue order is certified)
    omitted=(D-k)*math.exp(-(vals[-1]-vals[0])/THETA)/Z if k<D else 0
    w=weights/Z
    P=np.zeros((2,2),dtype=complex)
    phn=0
    for j in range(k):
        mat=vec[:,j].reshape(4,b)
        zz=mat[[0,3],:]
        P+=w[j]*(zz.conj()@zz.T)
        phn+=w[j]*np.dot(np.sum(abs(mat)**2,axis=0),Ns)
    free=float(vals[0]-THETA*math.log(Z))
    return {'m_total_phonon_less_than':m,'matrix_dimension':D,'k_low_states':k,
            'free_energy_300K_eV_low_spectrum':free,
            'pair_lambda_max_300K_low_spectrum':float(np.linalg.eigvalsh(P)[-1]),
            'mean_phonons_300K_low_spectrum':float(phn),
            'missing_finite_matrix_thermal_probability_upper':omitted,
            'free_energy_omitted_finite_matrix_upper_eV':THETA*math.log1p(omitted),
            'max_eigen_residual_eV':float(np.linalg.norm(H@vec-vec*vals,axis=0).max()),
            'infinite_Fock_thermal_error_not_inferred_from_small_m':True}

def main():
    rows=[do(m) for m in [3,4,6,8,10,12,14,16]]
    data={'temperature_K':300,'t_eV':T,'g_eV':G,'omega_eV':OM,
          'electronic_sector':'one up, one down on two sites; full phonon dynamics within declared total-number cutoff',
          'comparison':'Computed Gibbs(PHP), NOT normalized P Gibbs(H) P',
          'results':rows,'scope':'Finite dimer sanity check; no certified infinite-Fock thermal error at small m and no bulk phase.'}
    (ROOT/'results/r25_dimer_gibbs.json').write_text(json.dumps(data,indent=2))
    for v in rows:print('R25_DIMER',v['m_total_phonon_less_than'],v['free_energy_300K_eV_low_spectrum'],v['pair_lambda_max_300K_low_spectrum'],v['missing_finite_matrix_thermal_probability_upper'])
    assert rows[-1]['missing_finite_matrix_thermal_probability_upper']<1e-8
if __name__=='__main__':main()
