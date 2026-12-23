"""QSI-28 rigorous finite-matrix *regression* certificate.

Theorems in the paper have algebraic proofs for all finite volumes; this code
independently tests the six-leaf sharp current norm, exact finite Fourier
Parseval identities, arbitrary unitary-mode Parseval, Gibbs/ground-state
spectral measures and tetrahedral-frame neutron bounds.

No claim of bulk Coulomb-phase or gapless microscopic photons is made.
"""
from __future__ import annotations
import json, math
from pathlib import Path
import numpy as np
from qsi_core import Diamond, PRIM
from certify_thermal_local_R27 import spin_bonds, matrices, thermal_state

ROOT = Path(__file__).resolve().parent

def star_lowering(weights: np.ndarray) -> np.ndarray:
    n=len(weights);dim=1<<n
    B=np.zeros((dim,dim),complex)
    for s in range(dim):
        for j in range(n):
            if (s>>j)&1:
                B[s^(1<<j),s]+=weights[j]
    return B

def spectral_weight(O, gap, p, threshold):
    # O carries bra a, ket b: weights p_b times |O_ab|^2.
    return float(np.sum((np.abs(O)**2)*p[None,:]*(np.abs(gap)>=threshold)).real)

def local_envelope(omega, jstar, B):
    if omega<=0: return 0.25
    terms=[0.25, 12*jstar*jstar/(omega*omega)]
    if B>0 and omega>=2*B:
        m=math.floor(omega/(2*B))
        terms.append(36*(jstar/B)**2*4.**(-m))
    return min(terms)

def main():
    rng=np.random.default_rng(20261124)
    B=star_lowering(np.ones(6,dtype=complex))
    singular=np.linalg.svd(B,compute_uv=False)
    assert abs(singular[0]**2-12)<1e-12
    max_weighted_norm=0.
    for _ in range(24):
        weights=(rng.random(6)*np.exp(1j*rng.uniform(-np.pi,np.pi,6)))
        sv=np.linalg.svd(star_lowering(weights),compute_uv=False)[0]
        max_weighted_norm=max(max_weighted_norm,float(sv))
        assert sv <= 2*np.sqrt(3)*max(abs(weights)) +1e-12

    # Exact sharpness with a stationary *ground state* of the 7-spin star.
    # H= -[|up><down| B + h.c.] and [H,S_0^z]^dagger[H,S_0^z]=H^2.
    Hstar=np.block([[np.zeros((64,64)), -B],[-B.conj().T, np.zeros((64,64))]])
    evals, evecs=np.linalg.eigh(Hstar)
    assert abs(evals[0]**2-12)<1e-11
    sharp_mu2=float(np.linalg.norm(Hstar@evecs[:,0])**2)
    assert abs(sharp_mu2-12)<1e-11

    # Eight spins on two actual primitive pyrochlore cells. The induced bond
    # graph is finite; periodicity is NOT needed for Fourier Parseval.
    d=Diamond(3)
    cells=((0,0,0),(1,0,0))
    chosen=[idx for idx,e in enumerate(d.edges) if e[2] in cells]
    assert len(chosen)==8
    index={site:k for k,site in enumerate(chosen)}
    phys_bonds=[(index[i],index[j]) for i,j in spin_bonds(d)
                if i in index and j in index]
    assert len(phys_bonds)>0
    jvec=(rng.normal(size=len(phys_bonds))+.6j*rng.normal(size=len(phys_bonds)))*.12
    jstar=float(np.max(np.abs(jvec)))
    jzz=0.7
    fields=rng.normal(size=8)*.09
    H=matrices(8, phys_bonds, jvec, jzz, fields)
    assert np.linalg.norm(H-H.conj().T)<2e-12
    energy,U=np.linalg.eigh(H)
    gap=energy[:,None]-energy[None,:]
    # Explicit spin-1/2 z spectrum, 1/2 for bit 1, -1/2 for bit 0.
    zmat=np.asarray([[float((s>>i)&1)-.5 for s in range(256)] for i in range(8)])
    X=[U.conj().T@(zmat[i,:,None]*U) for i in range(8)]
    sub_to_inds={alpha:[index[k] for k in chosen if d.edges[k][3]==alpha] for alpha in range(4)}
    assert all(len(v)==2 for v in sub_to_inds.values())
    qs=(0.,np.pi)
    modes={(iq,a):sum((np.exp(-1j*q*c)*X[sub_to_inds[a][c]] for c in range(2)),
                       np.zeros_like(X[0]))/np.sqrt(2)
           for iq,q in enumerate(qs) for a in range(4)}
    axes=np.stack([d.axes[next(k for k in chosen if d.edges[k][3]==a)] for a in range(4)],axis=1)
    assert np.linalg.norm(axes@axes.T-(4/3)*np.eye(3))<2e-12
    # Within a cell, Bloch phases are arbitrary unit-modulus rotations in
    # sublattice index; use the actual fractional primitive offset of each spin.
    frac=[]
    for a in range(4):
        k=next(k for k in chosen if d.edges[k][2]==cells[0] and d.edges[k][3]==a)
        frac.append(float((d.rxyz[k]@np.linalg.inv(PRIM))[0]))
    ralpha=np.asarray(frac)
    B_T=12*(abs(jzz)/4+jstar)+float(max(abs(fields)))
    thresholds=(0.,.10,.35,.70,1.5,3.,6.,10.)
    checks=[]; max_parseval=0.;max_neutron_excess=0.;max_star_excess=0.
    plot_rows=[]
    for beta in (0.,.5,2.,math.inf):
        _,_,p=thermal_state(H,beta)
        for i in range(8):
            mu2=float(np.sum(np.abs(X[i])**2*p[None,:]*gap**2))
            max_star_excess=max(max_star_excess,mu2-12*jstar**2)
            assert mu2<=12*jstar*jstar+2e-11
        for omega in thresholds:
            local=np.asarray([spectral_weight(X[i],gap,p,omega) for i in range(8)])
            mode=np.asarray([[spectral_weight(modes[(qi,a)],gap,p,omega) for a in range(4)] for qi in range(2)])
            max_parseval=max(max_parseval,float(np.max(np.abs(mode.mean(axis=0)-[(local[sub_to_inds[a]].mean()) for a in range(4)]))))
            assert np.max(np.abs(mode.mean(axis=0)-np.array([local[sub_to_inds[a]].mean() for a in range(4)]))) <2e-12
            T=local_envelope(omega,jstar,B_T)
            assert np.max(local)<=T+2e-11
            # Fourier neutron observable: M_q^a=mu sum_alpha n_alpha^a
            # exp(-i q r_alpha) A_{q,alpha}, projected transverse to q.
            vals=[]; pwise=[]
            for iq,q in enumerate(qs):
                ph=np.exp(-1j*q*ralpha)
                Y=np.asarray([sum((axes[axis,a]*ph[a]*modes[(iq,a)] for a in range(4)),
                                    np.zeros_like(X[0])) for axis in range(3)])
                if iq==0:nhat=np.array([0.,0.,1.])
                else:
                    recip=np.linalg.inv(PRIM)[:,0]
                    nhat=recip/np.linalg.norm(recip)
                P=np.eye(3)-np.outer(nhat,nhat)
                mask=(np.abs(gap)>=omega)*p[None,:]
                cs=np.array([[np.sum(np.conj(Y[axis])*Y[axis2]*mask) for axis2 in range(3)] for axis in range(3)])
                neutron=float(np.trace(P@cs).real)
                vals.append(neutron)
                direct=4/3*mode[iq,:].sum()
                pwise.append(float(direct))
                max_neutron_excess=max(max_neutron_excess,neutron-direct)
                assert neutron<=direct+2e-11
            assert np.mean(vals)<=4/3*sum(local)/2 +2e-11
            assert np.mean(vals)<=16/3*T+2e-11
            # Markov/quantile: fraction of q exceeding any intensity threshold
            eta=.15
            fraction=sum(x>=eta for x in vals)/2
            assert fraction<=min(1.,(16/3*T)/eta)+2e-11
            checks.append(dict(beta='ground' if math.isinf(beta) else beta,
                 threshold=omega, local_average=float(local.mean()),
                 local_envelope=float(T),
                 neutron_avg=float(np.mean(vals)),neutron_bound=float((16/3)*T),
                 neutron_per_q=[float(x) for x in vals],
                 qbound=[float(x) for x in pwise]))
            if beta==.5:plot_rows.append((omega,float(np.mean(vals)),float((16/3)*T),
                                           float((4/3)*sum(local)/2)))
    # Full site-space unitary (including any twisted boundary basis) preserves
    # the sum of the spectral measures for each energy window, independently
    # of translation invariance. The matrix basis is complex and random here.
    C=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
    Q,R=np.linalg.qr(C)
    Q=Q*(np.diag(R)/np.abs(np.diag(R)))[None,:]
    assert np.linalg.norm(Q.conj().T@Q-np.eye(8))<1e-12
    _,_,p=thermal_state(H,2.)
    unitary_err=0.
    for omega in thresholds:
        transformed=[sum((Q[k,i]*X[i] for i in range(8)),np.zeros_like(X[0])) for k in range(8)]
        a=sum(spectral_weight(Y,gap,p,omega) for Y in transformed)/8
        b=sum(spectral_weight(Y,gap,p,omega) for Y in X)/8
        unitary_err=max(unitary_err,abs(a-b))
        assert abs(a-b)<2e-12
    result={
        'status':'PASS',
        'sharp_six_leaf_star_norm_squared':float(singular[0]**2),
        'ground_state_star_mu2_saturation':sharp_mu2,
        'random_weighted_stars_checked':24,
        'max_weighted_star_norm':max_weighted_norm,
        'spin_cluster_sites':8,'actual_induced_pyrochlore_bonds':len(phys_bonds),
        'local_thermal_cases':4*8,
        'momentum_resolved_windows_checked':len(checks)*2,
        'finite_temperature_threshold_tests':len(checks),
        'arbitrary_unitary_modes_checked':8,
        'max_Fourier_Parseval_residual':max_parseval,
        'max_unitary_Parseval_residual':unitary_err,
        'max_neutron_bound_excess':max_neutron_excess,
        'max_sharp_local_second_moment_excess':max_star_excess,
        'Jstar':jstar,'B_T':B_T,
        'test_values':checks,
        'plot_rows':plot_rows,
        'notes':'Finite tests are regressions; all-volume theorems follow from proofs.'}
    out=ROOT/'data'/'neutron_R28_certificate.json'
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print('PASS QSI-28',json.dumps({k:v for k,v in result.items() if k not in ('test_values','plot_rows')},indent=2))
    return result

if __name__=='__main__':main()
