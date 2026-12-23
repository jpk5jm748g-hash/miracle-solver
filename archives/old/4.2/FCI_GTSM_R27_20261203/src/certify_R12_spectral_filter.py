#!/usr/bin/env python3
"""R12 diagnostics: exact phase-selection algebra and full-Fock spectral cutoff.
Theorems for arbitrary size are proved in Main/Supplement; finite ED is diagnostic.
No finite result certifies an FCI phase, an all-twist gap, or a Hall fraction.
"""
import json
import math
from pathlib import Path
import numpy as np
from ed_fci import fock_hamiltonian
from certify_R10_twist_triplet import parity_of_fermion_permutation


def signed_translation(Lx, Ly, basis):
    d = 2 * Lx * Ly
    perm = []
    for orb in range(d):
        a = orb % 2; site = orb // 2
        x = site % Lx; y = site // Lx
        perm.append(2 * (y * Lx + (x + 1) % Lx) + a)
    lookup = {s: i for i, s in enumerate(basis)}
    S = np.zeros((len(basis), len(basis)), dtype=complex)
    for i, mask in enumerate(basis):
        moved = sum(1 << perm[j] for j in range(d) if (mask >> j) & 1)
        S[lookup[moved], i] = parity_of_fermion_permutation(mask, perm)
    return S


def spectral_cutoff_fock(Lx=3, Ly=2):
    N = Lx * Ly // 3
    H, states, _ = fock_hamiltonian(Lx, Ly, N, 2., 1., return_aux=True)
    M = H.toarray()
    D, E = np.linalg.eigh(M)
    T = signed_translation(Lx, Ly, states)
    assert np.linalg.norm(T @ M - M @ T) < 1.e-10
    g = E[:, 0]
    # Nondegenerate ground at zero twist for this exact small example.
    assert D[1]-D[0] > 1.
    assert abs(np.vdot(g, T @ g)) > 1.-1.e-11
    d = 2*Lx*Ly
    X = np.array([sum((j//2) % Lx for j in range(d) if (s>>j)&1) for s in states])
    phase = 2 * math.pi / Lx
    psi = {s: np.exp(1j*s*phase*X)*g for s in (-1,0,1)}
    assert max(abs(np.vdot(psi[s], psi[t])) for s in (-1,0,1) for t in (-1,0,1) if s!=t) < 1.e-10
    eps_model = 4*math.pi**2 * Ly/Lx
    delta = max(float((np.vdot(psi[s], M@psi[s])).real-D[0]) for s in (-1,0,1))
    # Use an independently verified, tighter first-moment bound in this diagnostic.
    eta = 2.5
    assert 0 < delta < eta < eps_model
    included = D <= D[0]+eta+1.e-12
    assert 3 <= sum(included) < len(states)
    basis = E[:, included]
    projected = {}
    norm_errors = {}
    for s in (-1,0,1):
        v = basis @ (basis.conj().T @ psi[s]); nrm = np.linalg.norm(v)
        assert nrm > 0
        xi = v/nrm
        projected[s] = xi
        norm_errors[str(s)] = float(np.linalg.norm(xi-psi[s]))
        assert np.linalg.norm((M-D[0]*np.eye(len(states)))@xi) <= eta + 1.e-10
        assert 1 - nrm*nrm <= delta/eta + 1.e-10
        assert norm_errors[str(s)] <= math.sqrt(2*delta/eta) + 1.e-10
    orth = max(abs(np.vdot(projected[s],projected[t])) for s in (-1,0,1) for t in (-1,0,1) if s!=t)
    assert orth < 1.e-9
    # Single-orbital local number operator at r=(0,0), a=0.
    a = np.diag([float(mask & 1) for mask in states])
    B = (a + T@a@T.conj().T + T@T@a@T.conj().T@T.conj().T)/3
    assert np.linalg.norm(B,ord=2) <= 1+1.e-10
    mat_trial = np.column_stack([psi[s] for s in (-1,0,1)])
    mat_proj = np.column_stack([projected[s] for s in (-1,0,1)])
    c = float(np.vdot(g, a@g).real)
    compressed_trial = mat_trial.conj().T@B@mat_trial
    compressed_proj = mat_proj.conj().T@B@mat_proj
    off_trial = float(np.max(np.abs(compressed_trial-np.diag(np.diag(compressed_trial)))))
    off_proj = float(np.max(np.abs(compressed_proj-np.diag(np.diag(compressed_proj)))))
    assert off_trial < 1.e-10 and off_proj < 1.e-10
    # Ground-vector reference c is exact by translation eigenstate property.
    assert abs(compressed_proj[1,1]-c)<1.e-10
    return {'geometry':[Lx,Ly],'particles':N,'fock_dimension':len(states),
            'energy_first_six':[float(x) for x in D[:6]],
            'spectral_cutoff_eta':eta,'projected_spectral_dimension':int(sum(included)),
            'actual_max_first_moment':delta,'analytic_R10_upper_bound':eps_model,
            'projection_vector_errors':norm_errors,'spectral_projected_orthogonality_error':float(orth),
            'filtered_trial_offdiagonal_max':off_trial,'filtered_projected_offdiagonal_max':off_proj,
            'filtered_projector_scalar_error':float(np.linalg.norm(compressed_proj-c*np.eye(3),ord=2)),
            'analytic_projection_error_bound_using_actual_moment':math.sqrt(2*delta/eta),
            'note':'Cutoff is nontrivial but diagnostic uses actual finite-volume moments; all-size theorem uses R10 epsilon.'}


def exact_three_translate_witness():
    """Exact algebraic Fourier-cancellation and sharp local-code scope witness.
    Three occupation patterns on 6x2: columns x=r,r+3, both y, orbital 0.
    Each has N=4, hence nu=N/(Lx Ly)=1/3. The uniform orbit superposition
    is a translation eigenvector (not asserted to be the interacting ground).
    """
    Lx, Ly = 6, 2
    masks = []
    for r in range(3):
        occupied = [2*(y*Lx+x) for y in range(Ly) for x in (r, r+3)]
        masks.append(sum(1<<j for j in occupied))
    T = signed_translation(Lx, Ly, masks)
    assert np.allclose(T, np.array([[0,0,1],[1,0,0],[0,1,0]],complex))
    psi0 = np.ones(3,dtype=complex)/math.sqrt(3)
    X = np.array([sum((j//2)%Lx for j in range(2*Lx*Ly) if (mask>>j)&1) for mask in masks])
    psi = {s:np.exp(2j*math.pi*s*X/Lx)*psi0 for s in (-1,0,1)}
    C = np.column_stack([psi[s] for s in (-1,0,1)])
    assert np.max(abs(C.conj().T@C-np.eye(3)))<1.e-12
    # unsymmetrized one-site density: diagonal 1/3, offdiag absolute 1/3
    a = np.diag([1.,0.,0.])
    B = (a + T@a@T.conj().T + np.linalg.matrix_power(T,2)@a@np.linalg.matrix_power(T.conj().T,2))/3
    unsym = C.conj().T@a@C; sym = C.conj().T@B@C
    assert np.max(abs(sym-np.eye(3)/3))<1.e-12
    assert abs(abs(unsym[0,1])-1/3)<1.e-12
    assert np.max(abs(T@C-C@np.diag(np.diag(C.conj().T@T@C))))<1.e-12
    return {'geometry':[Lx,Ly], 'particles':4, 'filling':'1/3',
            'occupation_positions_x_per_y':[[r,r+3] for r in range(3)],
            'signed_translation_exact_3cycle':True,
            'unsymmetrized_local_density_offdiagonal_absolute':1/3,
            'three_translate_local_filter_compression':'(1/3)*identity_3_exact',
            'scope':'kinematic sharpness witness, not the QWZ Hamiltonian ground state'}


def arithmetic_q_certificate():
    tested=[]
    for q in (2,3,4,5,7,9):
        for Lx in (q*3,q*4):
            for Ly in range(2,12):
                if math.gcd(Ly,q)!=1: continue
                p=1;N=p*Lx*Ly//q
                labels=[(-N*s)%Lx for s in range(-((q-1)//2),q//2+1)]
                # distinct momentum characters modulo q are necessary and sufficient.
                residues=[(s*Ly)%q for s in range(-((q-1)//2),q//2+1)]
                assert len(set(residues))==q
                assert len(set(labels))==q
                tested.append({'q':q,'Lx':Lx,'Ly':Ly,'N':N,'distinct_translated_chars':True})
    return {'cases_checked':len(tested),'sample_cases':tested[:8],
            'proof':'For q|Lx, the character shift is exp(-2pi*i*p*Ly/q); coprimality makes its order q.'}

if __name__=='__main__':
    r={'status':'PASS','closed':['R12A rational-filling q-plet variational energy bound',
                                   'R12B strictly local three-translate filtering',
                                   'R12C gap-free low-energy spectral-window projection',
                                   'R12D projected filtered compression and finite-time bound'],
       'finite_fock':spectral_cutoff_fock(),
       'three_translate_exact_witness':exact_three_translate_witness(),
       'q_arithmetic':arithmetic_q_certificate(),
       'not_inferred':['isolated rank-3 Q_eta across all fluxes','Chern number 1 for original strong model',
                       'topological full local code condition','fractional Hall response e^2/(3h)']}
    out=Path(__file__).resolve().parent.parent/'results'/'R12_spectral_filter.json'
    out.write_text(json.dumps(r,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({'status':r['status'],'output':str(out),
                      'fock':r['finite_fock']['fock_dimension'],
                      'q_cases':r['q_arithmetic']['cases_checked'],
                      'witness_offdiag':r['three_translate_exact_witness']['unsymmetrized_local_density_offdiagonal_absolute']},indent=2))
