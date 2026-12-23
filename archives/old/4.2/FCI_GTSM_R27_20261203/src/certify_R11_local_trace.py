#!/usr/bin/env python3
"""R11: independent Fock diagnostics of exact local gauge equivalence.

All-size proofs are analytic in Main/Supplement; no finite-ED data are
used to infer topological order or a uniform spectral gap.
"""
import json, math
from pathlib import Path
import numpy as np
from ed_fci import TX, fermion_sign, fock_hamiltonian
from certify_R10_twist_triplet import parity_of_fermion_permutation


def reduced_first_four(state_vector, states, norb):
    # Region (x,y)=(0,0),(1,0); its four orbitals are contiguous in the
    # canonical fermion order. No Jordan-Wigner reordering is required.
    A = np.zeros((16,1<<(norb-4)),dtype=complex)
    for value,bitmask in zip(state_vector,states):
        A[bitmask & 15, bitmask >> 4] += value
    return A@A.conj().T


def x_hopping_matrix(Lx,Ly,states):
    n=2*Lx*Ly; which={s:i for i,s in enumerate(states)}
    H=np.zeros((len(states),len(states)),complex)
    for col,s in enumerate(states):
        for y in range(Ly):
            for x in range(Lx):
                for a in range(2):
                    for b in range(2):
                        source=2*(y*Lx+x)+b
                        target=2*(y*Lx+(x+1)%Lx)+a
                        z=TX[a,b]
                        f=fermion_sign(s,source,target)
                        if f is not None:
                            new,sign=f; H[which[new],col]+=z*sign
                        f=fermion_sign(s,target,source)
                        if f is not None:
                            new,sign=f; H[which[new],col]+=z.conjugate()*sign
    return H


def full_fock_test(Lx=3,Ly=2):
    N=Lx*Ly//3; H,states,_=fock_hamiltonian(Lx,Ly,N,2.,1.,return_aux=True)
    M=H.toarray(); D,V=np.linalg.eigh(M)
    gs=V[:,0]; E0=float(D[0]); norb=2*Lx*Ly
    # Select an exact translation-sector ground vector (within floating precision)
    permutation=[]
    for orb in range(norb):
        a=orb%2;site=orb//2;x=site%Lx;y=site//Lx
        permutation.append(2*(y*Lx+(x+1)%Lx)+a)
    which={s:i for i,s in enumerate(states)}
    Sx=np.zeros_like(M)
    for i,mask in enumerate(states):
        translated=sum(1<<permutation[j] for j in range(norb) if (mask>>j)&1)
        Sx[which[translated],i]=parity_of_fermion_permutation(mask,permutation)
    assert np.linalg.norm(Sx@M@Sx.T-M)<1e-10
    ix=np.where(abs(D-D[0])<1e-9)[0]
    G=V[:,ix];eig,T=np.linalg.eig(G.conj().T@Sx@G)
    gs=G@T[:,0];gs/=np.linalg.norm(gs)
    xx=np.array([sum((j//2)%Lx for j in range(norb) if (mask>>j)&1) for mask in states])
    alpha=2*math.pi/Lx
    psi={s:np.exp(1j*s*alpha*xx)*gs for s in (-1,0,1)}
    # all occupation-pattern probabilities unchanged EXACTLY analytically
    probs={s:abs(psi[s])**2 for s in (-1,0,1)}
    prob_err=max(float(np.max(abs(probs[s]-probs[0]))) for s in (-1,1))
    assert prob_err<1e-13
    gram=np.array([[np.vdot(psi[s],psi[t]) for t in (-1,0,1)] for s in (-1,0,1)])
    orth_err=float(np.max(abs(gram-np.eye(3))))
    assert orth_err<1e-9
    rho={s:reduced_first_four(psi[s],states,norb) for s in (-1,0,1)}
    Q=np.diag([((i>>2)&1)+((i>>3)&1) for i in range(16)])
    # x=0 orbitals 0,1, x=1 orbitals 2,3, and local twist=exp(i s alpha Q)
    local_cov_err=0.
    for s in (-1,0,1):
        w=np.exp(1j*s*alpha*np.diag(Q))
        target=w[:,None]*rho[0]*w.conj()[None,:]
        local_cov_err=max(local_cov_err,float(np.max(abs(rho[s]-target))))
    assert local_cov_err<1e-10
    ent_err=max(float(np.max(abs(np.linalg.eigvalsh(rho[s])-np.linalg.eigvalsh(rho[0])))) for s in (-1,1))
    assert ent_err<1e-10
    trace_dists={}
    for s,t in [(-1,0),(0,1),(-1,1)]:
        trace_dist=float(np.sum(abs(np.linalg.eigvalsh(rho[s]-rho[t]))))
        upper=min(2.,4*math.pi*abs(s-t)*2*1/Lx)
        assert trace_dist<=upper+1e-10
        trace_dists[f'{s}_to_{t}']={'trace_norm':trace_dist,'analytic_upper_bound':upper}
    # For a=on-bond x hopping, A_av=Hx/M, translation invariant, ||a||=1.
    hx=x_hopping_matrix(Lx,Ly,states)/(Lx*Ly)
    P=np.column_stack([psi[s] for s in (-1,0,1)])
    compressed=P.conj().T@hx@P
    off=float(np.max(abs(compressed-np.diag(np.diag(compressed)))))
    diag_err=float(np.max(abs(np.diag(compressed)-compressed[1,1])))
    assert off<1e-9
    assert diag_err<=4*math.pi*2/Lx+1e-9
    # Exact spectral-moment metastability inequality, with ED only as a check.
    times=[]
    for tau in (0.01,0.1):
        eps=4*math.pi**2*Ly/Lx
        for s in (-1,1):
            phases=np.exp(-1j*tau*(D-E0))
            evolved=V@(phases*(V.conj().T@psi[s]))
            distance=float(np.linalg.norm(evolved-psi[s]))
            upper=math.sqrt(2*abs(tau)*eps)
            assert distance<=upper+1e-10
            times.append({'tau':tau,'s':s,'Hilbert_distance':distance,'spectral_bound':upper})
    return {'Lx':Lx,'Ly':Ly,'N':N,'Fock_dimension':len(states),
            'interaction_U':2,'interaction_V':1,
            'ground_energy':E0,'twist_orthogonality_error':orth_err,
            'global_occupation_statistics_error':prob_err,
            'local_unitary_covariance_error':local_cov_err,
            'entanglement_eigenvalue_error':ent_err,
            'two_site_trace_distances':trace_dists,
            'averaged_x_kinetic_offdiagonal_max':off,
            'averaged_x_kinetic_diagonal_spread':diag_err,
            'time_evolution_checks':times,
            'note':'Finite ED is only a diagnostic; all-size inequalities follow from local CAR algebra.'}


def exact_bell_pair_test():
    # Fixed-charge spectator tensor factor and a one-electron Bell pair at
    # x=0,x=1. The rest can hold N-1 electrons for any admissible Lx,Ly.
    # Local pure state amplitudes are (1,exp(i*s*2pi/Lx))/sqrt(2),
    # whose reduced density differences have trace norm exactly
    # 2*abs(sin((s-t)*pi/Lx)). This is a purely kinematic test.
    trials=[]
    for Lx in (30,300,3000):
        for s,t in [(-1,0),(-1,1)]:
            exact=2*abs(math.sin((s-t)*math.pi/Lx))
            bound=min(2.,4*math.pi*abs(s-t)*2/Lx)
            assert exact<=bound
            trials.append({'Lx':Lx,'s':s,'t':t,'trace_norm_analytic':exact,'bound':bound})
    return trials


if __name__=='__main__':
    report={'status':'PASS','theorem_scope':'Original U=2,V=1,one-third-filling twist trial states, not globally isolated FCI projector',
            'proof':'Exact CAR on-site gauge factorization + fixed-charge local superselection + trace-norm commutator diameter; see Supplement R11',
            'full_fock_diagnostic':full_fock_test(),
            'large_size_exact_kinematic_examples':exact_bell_pair_test(),
            'closed':['R11A','R11B','R11C','R11D conditional implication','R11E'],
            'not_closed':['uniform original E4-E3 gap','offdiagonal local code condition for arbitrary local operators','original all-flux Chern=1','e^2/(3h) Hall response']}
    path=Path(__file__).resolve().parent.parent/'results'/'R11_local_trace.json'
    path.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({'status':'PASS','path':str(path),'full_fock_diagnostic':report['full_fock_diagnostic']},indent=2))
