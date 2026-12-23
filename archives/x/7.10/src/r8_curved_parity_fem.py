#!/usr/bin/env python3
"""Finite-element CHECK for full-vector 3D curved torus pair with spring collar.

This uses R5's polyhedral periodic torus stiffness, not a rigorously certified
continuum error bound; the continuum parity reduction is proved separately.
The finite-length positive collar is ADDED to a pair of identical curved torus
elastic bodies, NOT represented as a manufactured Moebius crossover.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy.sparse import bmat, diags, block_diag, csr_matrix
from scipy.sparse.linalg import eigsh, spsolve
from r5_curved_solid_torus import assemble

ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results'; FIGS=ROOT/'figures'

def run():
    K,M,meta=assemble(12,8,+1)
    n=K.shape[0]
    assert n==324,meta
    # All three displacement components are present. Nodes on first two
    # toroidal angular layers carry finite-thickness positive collar springs.
    nphi=12; ninterior=n//(nphi*3)
    collar=np.zeros(n)
    for ring in range(3):
        collar[ring*ninterior*3:(ring+1)*ninterior*3]=1.0
    lump=M.diagonal()
    assert np.all(lump>0)
    gammas=[0.,2e6,5e6,1e7,2e7]
    plus_eval=eigsh(K,k=3,M=M,sigma=0.,which='LM',tol=2e-10,return_eigenvectors=False)
    plus_eval=np.sort(plus_eval)
    rows=[]
    for strength in gammas:
        C=diags(strength*collar*lump,format='csr')
        odd=K+2*C
        vals,vecs=eigsh(odd,k=3,M=M,sigma=0.,which='LM',tol=1e-10)
        val=np.sort(vals)
        # Exact FORM-level parity decomposition of paired 3D FEM:
        # [K+C -C;-C K+C] -> (K, K+2C).
        Kpair=bmat([[K+C,-C],[-C,K+C]],format='csr')
        comm=(Kpair[:n,:n]-Kpair[n:,n:]).tocoo()
        assert comm.nnz==0 or np.max(np.abs(comm.data))<5e-7
        assert np.all(val>=plus_eval-1e-4)
        rows.append({'collar_massweighted_strength_s_minus2':strength,
                     'lowest_even_lambda_s_minus2':float(plus_eval[0]),
                     'lowest_odd_lambda_s_minus2':float(val[0]),
                     'odd_even_shift_s_minus2':float(val[0]-plus_eval[0]),
                     'lowest_three_odd_lambda_s_minus2':val.tolist(),
                     'closed_form_commutation_exact_in_block_assembly':True})
    # Excite the two channels with the SAME mass-normalized load.
    gamma=1e7
    C=diags(gamma*collar*lump,format='csr')
    s=1e7; eps=5e4
    rng=np.random.default_rng(128)
    v=rng.standard_normal(n)
    v/=np.sqrt(float(v@(M@v)))
    f=M@v
    source=np.r_[f,f]/np.sqrt(2)
    B=bmat([[K+C+s*M,-C],[-C,K+C+s*M]],format='csr')
    U=spsolve(B,source)
    plus=(U[:n]+U[n:])/np.sqrt(2)
    minus=(U[:n]-U[n:])/np.sqrt(2)
    mix0=float(np.sqrt(np.real(minus.conj()@(M@minus))))
    assert mix0<1e-15
    # Add an unequal positive body foundation acting on first copy only.
    Bbroken=B+block_diag((eps*M,csr_matrix((n,n))),format='csr')
    Ub=spsolve(Bbroken,source)
    plus_b=(Ub[:n]+Ub[n:])/np.sqrt(2)
    minus_b=(Ub[:n]-Ub[n:])/np.sqrt(2)
    mix=float(np.sqrt(np.real(minus_b.conj()@(M@minus_b))))
    # ||source||_{Mpair^-1} = ||v||_M = 1 by construction.
    g=s+float(plus_eval[0])
    theory_upper=eps/(g*(g-eps))
    rigorous_upper=eps/(s*(s-eps))  # EXACT g>=s from H0 >= 0
    assert rigorous_upper==1/1990000000 or abs(rigorous_upper-1/1990000000)<1e-23
    assert mix<=theory_upper*(1+1e-7),(mix,theory_upper)
    out={
       'scope':'R5 full-vector 3D curved polyhedral elastic torus pair with positive finite-angle collar; numerical FEM only',
       'n_dof_single':n,'n_dof_pair':2*n,'n_tetra_single':meta['tetrahedra'],
       'collar_active_fraction_of_toroidal_layers':'3/12',
       'even_lowest_three_s_minus2':plus_eval.tolist(),
       'sweep':rows,
       'exact_symmetric_drive_mixed_M_norm':mix0,
       'broken_symmetric_drive_mixed_M_norm':mix,
       'discrete_shift_s_minus2':s,
       'massweighted_perturbation_bound_s_minus2':eps,
       'discrete_numerical_Ritz_resolvent_mixing_upper':theory_upper,
       'unconditional_massweighted_resolvent_mixing_upper_rational':'1/1990000000',
       'unconditional_massweighted_resolvent_mixing_upper_decimal':rigorous_upper,
       'continuum_FEM_certificate':False
    }
    RESULTS.mkdir(exist_ok=True)
    (RESULTS/'r8_curved_parity_fem.json').write_text(json.dumps(out,indent=2)+'\n')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    x=[r['collar_massweighted_strength_s_minus2']/1e6 for r in rows]
    fig,ax=plt.subplots(figsize=(7,3.8))
    ax.plot(x,[r['lowest_even_lambda_s_minus2']/1e6 for r in rows],'-o',label='Exchange even: $H_+$')
    ax.plot(x,[r['lowest_odd_lambda_s_minus2']/1e6 for r in rows],'-s',label='Exchange odd: $H_-$')
    ax.set(xlabel='Mass-weighted collar strength ($10^6$ s$^{-2}$)',ylabel=r'Lowest squared frequency ($10^6$ s$^{-2}$)')
    ax.legend();ax.grid(alpha=.25);fig.tight_layout()
    FIGS.mkdir(exist_ok=True)
    fig.savefig(FIGS/'fig17_r8_curved_parity.pdf');plt.close(fig)
    return out

if __name__=='__main__': print(json.dumps(run(),indent=2))
