#!/usr/bin/env python3
"""Local verification tests; failures give specific violated interfaces."""
import json
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from lattice import Parameters, build, site,exact_edge_mode, gaussian_certification
from interval_cert import certify
from bulk_t3 import build_t3,exact_mode,verify
from fem_torus import assemble

def test_all():
    p=Parameters()
    K,_,info=build(p)
    assert K.shape==(p.dim,p.dim), 'matrix dimension mismatch'
    assert (K-K.T).nnz==0, 'stiffness matrix violates exact matrix symmetry'
    assert eigsh(K,k=1,which='SA',return_eigenvectors=False)[0]>0, 'nonpositive physical stiffness'
    for sigma in [-1,1]:
        for az in [1,2,3,4,5,6,7]:
            for n in [0,1,3,5]:
                psi,lam,_=exact_edge_mode(p,p_angular=az,sigma=sigma,n=n)
                assert abs(np.linalg.norm(psi)-1)<1e-12
                assert np.linalg.norm(K@psi-lam*psi)<2e-12, (sigma,az,n)
    # P must commute with K, exactly up to roundoff.
    x=np.random.default_rng(55).standard_normal((p.N,2,p.S))
    P=lambda v: v.reshape(p.N,2,p.S)[:,::-1,:].ravel()
    comm=np.linalg.norm(K@P(x.ravel()) - P(K@x.ravel()))
    assert comm<1e-12, ('channel exchange symmetry broken',comm)
    # compare twisted and untwisted odd edge modes
    Kunt,_,_=build(p,twisted=False)
    psiu,lu,_=exact_edge_mode(p,p_angular=1,sigma=-1,twisted=False)
    assert np.linalg.norm(Kunt@psiu-lu*psiu)<2e-12
    psit,lt,_=exact_edge_mode(p,p_angular=1,sigma=-1,twisted=True)
    assert lt-lu>0.02
    # radial index survives arbitrary positive t1h,t2h with exactly compensated diagonal
    rng=np.random.default_rng(29)
    R=p.R
    a=0.3+0.5*rng.random(R)
    b=2+0.8*rng.random(R)
    T=np.zeros((2*R+1,2*R+1))
    for h in range(R):
        T[2*h,2*h+1]=T[2*h+1,2*h]=a[h]
        T[2*h+1,2*h+2]=T[2*h+2,2*h+1]=b[h]
    z=np.zeros(2*R+1)
    z[0]=1
    for h in range(R):z[2*h+2]=-a[h]/b[h]*z[2*h]
    z/=np.linalg.norm(z)
    assert np.linalg.norm(T@z)<1e-14, 'nonuniform radial chiral index recurrence fails'
    # exact-rational interval certificate
    cert=certify(); assert cert['strict_positivity_proved']
    # T^3 direct matrix and exact-mode check
    bulk=verify();assert bulk['exact_mode_residual_N_per_m']<1e-13
    # FEM matrices must be real symmetric, and consistent mass is positive
    FK,FM,meta=assemble(N=8,M=8,radial_rings=2,sign=-1)
    assert np.max(abs((FK-FK.T).data))<1e-10 if (FK-FK.T).nnz else True
    assert eigsh(FM,k=1,which='SA',return_eigenvectors=False)[0]>0
    assert eigsh(FK,k=1,which='SA',return_eigenvectors=False)[0]>0
    # Manufacturing ensemble 99% event and its explicit spectral-margin positivity
    g=gaussian_certification(p)
    assert g['simulated_event_below_threshold']
    assert g['global_gap_if_Gaussian_event_N_per_m']>0.64
    print('PASSED: exact radial and toroidal spectra, positive springs, parity, 3D T3, FEM symmetry, rational intervals, Gaussian event.')
    print('model dimension',p.dim, 'FEM sample DOFs',meta['ndof'], 'exchange commutator norm',comm)

if __name__=='__main__':test_all()
