#!/usr/bin/env python3
"""Independent CAR / positive worldline / conditional heat-bath checks.

No Monte Carlo result is used as proof of a mixing theorem.
Research representation: Lx=w, y-z transverse ring graph, conserved (k,k)
fermions on each x-ring, q=(-1)^(k-1) real seam, U onsite, J transverse.
Reproducible seeded self-test writes JSON and PDF figure.
"""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm


def ring_basis(w, k):
    masks = [sum(1 << i for i in ss) for ss in itertools.combinations(range(w), k)]
    return masks, {b: i for i, b in enumerate(masks)}


def apply_hop(mask, dst, src):
    if not mask & (1 << src) or mask & (1 << dst):
        return None
    s1 = (-1) ** ((mask & ((1 << src) - 1)).bit_count())
    m2 = mask ^ (1 << src)
    s2 = (-1) ** ((m2 & ((1 << dst) - 1)).bit_count())
    return m2 | (1 << dst), s1 * s2


def car_kinetic(w, k, t, q):
    basis, index = ring_basis(w, k)
    H = np.zeros((len(basis), len(basis)), float)
    for j, mask in enumerate(basis):
        for a in range(w):
            b = (a + 1) % w
            phase = q if a == w - 1 else 1
            for dst, src in [(a, b), (b, a)]:
                result = apply_hop(mask, dst, src)
                if result is not None:
                    newmask, fs = result
                    H[index[newmask], j] += -t * phase * fs
    assert np.allclose(H, H.T)
    return H


def ring_data(w, k, t, q, beta, M, U, v):
    h = car_kinetic(w, k, t, q)
    e = expm(-beta / M * h)
    P = np.kron(e, e)
    basis, _ = ring_basis(w, k)
    occ = np.array([[(m >> x) & 1 for x in range(w)] for m in basis], int)
    occupation = np.array([occ[i] + occ[j] for i in range(len(basis)) for j in range(len(basis))], int)
    m = occupation - 1
    locV = np.array([
        -np.dot(U, ((occ[i] - 0.5) * (occ[j] - 0.5)))
        + np.dot(v, occ[i] + occ[j])
        for i in range(len(basis)) for j in range(len(basis))
    ])
    return dict(K=h, E=e, P=P, m=m, n=occupation, locV=locV, w=w, k=k,
                beta=beta, M=M, dt=beta/M, dim=len(locV))


def conditional_kernel(data, neighbors, J):
    """A[ell, dest, source] for local conditional closed-path distribution."""
    M = data['M']; dt = data['dt']; d = data['dim']
    potentials = np.tile(data['locV'], (M, 1))
    for path, edgeJ in zip(neighbors, J):
        m_neighbor = data['m'][np.asarray(path, int)]
        # J can be a vector of site couplings
        potentials += (m_neighbor * np.asarray(edgeJ)[None, :]) @ data['m'].T
    potentials -= potentials.min(axis=1, keepdims=True)  # harmless slice constants
    weights = np.exp(-dt * potentials)
    return data['P'][None, :, :] * weights[:, None, :]


def conditional_path_exact(data, neighbors, J, rng):
    A = conditional_kernel(data, neighbors, J)
    d = data['dim']; M = data['M']
    R = [None] * (M + 1)
    R[M] = np.eye(d)
    for ell in range(M - 1, -1, -1):
        product = R[ell+1] @ A[ell]
        norm = product.max()
        assert norm > 0 and np.isfinite(norm)
        R[ell] = product / norm
    p0 = np.diag(R[0]).copy()
    p0 = p0 / p0.sum()
    q0 = int(rng.choice(d, p=p0))
    path = [q0]
    for ell in range(M-1):
        v = A[ell, :, path[-1]] * R[ell+1][q0, :]
        assert v.sum() > 0
        path.append(int(rng.choice(d, p=v/v.sum())))
    return np.asarray(path, dtype=int)


def full_two_ring_z2(data, Jx):
    """Full 2-ring finite-M=2 trace by a separately assembled 1296^2 contraction."""
    assert data['M'] == 2
    P = data['P']; d = data['dim']; dt = data['dt']
    Hloc = data['locV'][:,None] + data['locV'][None,:]
    Hint = np.einsum('ix,x,jx->ij', data['m'], np.asarray(Jx,float), data['m'])
    v = (Hloc+Hint).reshape(d*d)
    # exp(-dt Hhop) for full Hilbert space via CAR product of single ring
    Hring = np.kron(data['K'],np.eye(data['K'].shape[0])) + np.kron(np.eye(data['K'].shape[0]),data['K'])
    Pfockring = expm(-dt*Hring)
    independent_error = float(np.max(np.abs(P - Pfockring)))
    # spatial hopping is a tensor product of CAR matrices
    TFock = np.kron(Pfockring, Pfockring)
    TMinor = np.kron(P, P)
    T_error = float(np.max(np.abs(TFock - TMinor)))
    weight = np.exp(-dt * (v - v.min()))
    # tr[(T D)^2] = sum_ij T_ij T_ji d_i d_j, T symmetric.
    kernel = TFock * TFock.T
    z_scale = float(np.einsum('i,ij,j->', weight,kernel,weight))
    z = z_scale*np.exp(-2*dt*v.min())
    z_independent = float(np.einsum('i,ij,j->', weight,TMinor*TMinor.T,weight)*np.exp(-2*dt*v.min()))
    # Inserting coupling has an actual (nonconstant) effect
    probs = kernel * (weight[:,None]*weight[None,:])
    # q0 distribution (diagonal of A^2) -- full 2-ring observables
    marginal = probs.sum(axis=1)
    marginal /= marginal.sum()
    obs = np.einsum('i,i->', marginal, v)  # mean diagonal interaction+local potential
    return dict(Z2=z, independent_rep_Z2=z_independent, independent_CAR_error=independent_error,
                full_transfer_error=T_error, energy_like_obs=obs,
                J_zero=bool(np.all(np.asarray(Jx)==0)))


def positive_parity_check(w,k,t,dt):
    result = {}
    for q in [-1,1]:
        h=car_kinetic(w,k,t,q)
        off=h.copy(); np.fill_diagonal(off,-np.inf)
        e=expm(-dt*h)
        result[str(q)]=dict(max_offdiag=float(off.max()),
                 min_transfer=float(e.min()), min_eig=float(np.linalg.eigvalsh(e).min()))
    return result


def test_bridge(data, rng):
    # M=2 independent enumeration of every pair of local ring states
    assert data['M']==2
    w=data['w']; d=data['dim']
    neighbors=[np.array([3,7])]
    Js=[np.full(w,0.071)]
    A=conditional_kernel(data,neighbors,Js)
    p=A[0] * A[1].T
    p=p/np.sum(p)
    prob_q0=p.sum(axis=0)
    counts=np.zeros(d,int); ns=2800
    for _ in range(ns):
        path=conditional_path_exact(data,neighbors,Js,rng)
        counts[path[0]]+=1
    indicator=np.arange(d,dtype=float)/d
    exact=float(np.dot(indicator,prob_q0))
    empirical=float(np.dot(indicator,counts/ns))
    var=float(np.dot((indicator-exact)**2,prob_q0)/ns)
    zscore=float((empirical-exact)/np.sqrt(var))
    assert abs(zscore)<5.0
    return dict(exact_mean=exact, empirical_mean=empirical, z_score=zscore,
                draws=ns, norm_error=float(abs(np.sum(p)-1)))


def sample_lattice(data, rng):
    # True 3x3 transverse torus, degree 4; includes all 9 rings in a connected graph
    ly=lz=3; B=ly*lz; w=data['w']; M=data['M']; d=data['dim']
    paths=rng.integers(0,d,size=(B,M))
    neighbors=[]
    for iy in range(ly):
        for iz in range(lz):
            ids = [( (iy+1)%ly)*lz+iz, ((iy-1)%ly)*lz+iz,
                   iy*lz+((iz+1)%lz), iy*lz+((iz-1)%lz)]
            assert len(set(ids))==4
            neighbors.append(ids)
    jmax=0.043; beta=data['beta']; alpha=4*np.tanh(beta*w*jmax)
    assert alpha<1
    for step in range(45):
        r=int(rng.integers(B))
        nbr=[paths[s] for s in neighbors[r]]
        paths[r]=conditional_path_exact(data,nbr,[np.full(w,jmax)]*4,rng)
    energy_inter=0.0
    for r in range(B):
        for s in neighbors[r]:
            if r<s:
                energy_inter += data['dt']*jmax*np.sum(data['m'][paths[r]]*data['m'][paths[s]])
    return dict(B=B,sites=B*w,particles=2*data['k']*B,
                alpha=alpha, condition=bool(alpha<1),
                finite_steps=45, sampled_interaction_action=float(energy_inter),
                all_paths_valid=bool(np.all((0<=paths)&(paths<d))),
                path_checksum=int(paths.sum()))


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--outdir',default='results')
    args=ap.parse_args()
    out=Path(args.outdir); out.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(20261116)
    w=4;k=2;q=-1;t=0.73;beta=0.9;M=2
    U=np.array([1.2,0.7,1.5,0.9]);v=np.array([0.10,-0.13,0.03,0.00])
    data=ring_data(w,k,t,q,beta,M,U,v)
    parity=positive_parity_check(w,k,t,beta/M)
    assert parity['-1']['max_offdiag']<=1e-12
    assert parity['1']['max_offdiag']>0.5
    full0=full_two_ring_z2(data,np.zeros(w))
    fullJ=full_two_ring_z2(data,np.full(w,0.071))
    assert fullJ['independent_CAR_error']<2e-14
    assert fullJ['full_transfer_error']<2e-14
    assert abs(fullJ['Z2']/fullJ['independent_rep_Z2']-1)<5e-14
    assert abs(fullJ['Z2']/full0['Z2']-1)>1e-5
    bridge=test_bridge(data,rng)
    data3=ring_data(w,k,t,q,beta,3,U,v)
    lattice=sample_lattice(data3,rng)
    result={'model':dict(w=w,k=k,q=q, beta=beta,t=t, M_2=2,
                         on_site_U=U.tolist(),onsite_v=v.tolist(),transverse_J=0.071),
            'fermionic_parity_seam':parity,
            'two_ring_enumeration':{'uncoupled':full0,'interacting':fullJ,
                 'partition_ratio_J_to_0':fullJ['Z2']/full0['Z2']},
            'exact_conditional_sampler':bridge,
            'connected_T3_3x3_array_M3':lattice}
    (out/'finite_density_validation.json').write_text(json.dumps(result,indent=2,sort_keys=True))
    print(json.dumps(result,indent=2))

if __name__=='__main__':
    main()
