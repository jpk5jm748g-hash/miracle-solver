#!/usr/bin/env python3
"""Independent exact finite-M HS sampler in fixed-(k,k) canonical sectors.

When the k-particle spatial transfer E^(wedge k) is entrywise nonnegative,
the positive pair-worldline transfer Q permits independent closed-loop sampling,
followed by conditionally independent Gaussian Hubbard--Stratonovich fields.
Polynomial (real-arithmetic) for fixed k; not a finite-density theorem.
"""
from __future__ import annotations
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm, eigvalsh


def ring_k(n, t=0.7, q=1, v=None):
    if n < 3 or q not in [-1, 1]:
        raise ValueError('Require n>=3, q=+/-1')
    K = np.diag(np.zeros(n) if v is None else np.asarray(v, dtype=float))
    for x in range(n):
        y = (x+1)%n
        amplitude = -t*(q if x == n-1 else 1)
        K[x,y] += amplitude
        K[y,x] += amplitude
    return K


def torus_3d(dims=(3,3,3), hoppings=(0.25,0.31,0.29), v=None):
    if min(dims)<3:
        raise ValueError('For the paper use T3 side lengths >=3')
    n=int(np.prod(dims))
    K=np.diag(np.zeros(n) if v is None else np.asarray(v,dtype=float))
    for coord in np.ndindex(*dims):
        i=np.ravel_multi_index(coord,dims)
        for a,ta in enumerate(hoppings):
            neigh=list(coord);neigh[a]=(neigh[a]+1)%dims[a]
            j=np.ravel_multi_index(tuple(neigh),dims)
            K[i,j]-=ta; K[j,i]-=ta
    return K


def subsets(n,k):
    return list(itertools.combinations(range(n),k))


def compound(E, base):
    D=len(base)
    out=np.empty((D,D),dtype=np.result_type(E.dtype,np.float64))
    for a,S in enumerate(base):
        for b,T in enumerate(base):
            out[a,b]=np.linalg.det(E[np.ix_(S,T)])
    return out


def k_hopping_by_car(K, base):
    """Independent CAR construction, not via matrix minors."""
    n=K.shape[0];D=len(base)
    lookup={S:i for i,S in enumerate(base)}
    H=np.zeros((D,D),dtype=np.result_type(K.dtype,np.float64))
    for a,S in enumerate(base):
        mask=sum(1<<i for i in S)
        for i in S:
            hole=mask^(1<<i)
            sign_ann=(-1)**(int(mask&((1<<i)-1)).bit_count())
            for j in range(n):
                if hole&(1<<j):
                    continue
                sign_cre=(-1)**(int(hole&((1<<j)-1)).bit_count())
                mask_new=hole|(1<<j)
                T=tuple(k for k in range(n) if mask_new&(1<<k))
                b=lookup[T]
                H[b,a]+=K[j,i]*sign_ann*sign_cre
    assert np.allclose(H,H.conj().T,atol=1e-12)
    return H


def prepare(K, U, beta, M, k, check_car=True):
    n=K.shape[0]; U=np.asarray(U,dtype=float)
    if beta<0 or M<1 or not(1<=k<=n) or np.any(U<0):
        raise ValueError('Invalid parameters')
    base=subsets(n,k);d0=len(base);D=d0*d0
    E=expm(-beta/M*K)
    if k==1:
        Ek=E.copy()
    else:
        Ek=compound(E,base)
    if np.min(Ek)<-2e-12:
        raise ValueError('Nonnegative k-particle transfer fails in the given gauge')
    Ek=np.maximum(Ek,0)
    occ=np.zeros((d0,n),dtype=float)
    for a,S in enumerate(base): occ[a,list(S)]=1
    up=np.repeat(np.arange(d0),d0)
    down=np.tile(np.arange(d0),d0)
    # V(q)=-sum_i U_i(s_i-1/2)(t_i-1/2), exact centered Hubbard interaction.
    occ_up=occ[up];occ_down=occ[down]
    V=-np.sum(U[None,:]*(occ_up-0.5)*(occ_down-0.5),axis=1)
    T=np.kron(Ek,Ek)*np.exp(-beta/M*V)[None,:]
    assert np.min(T)>=-1e-10 and np.all(np.isfinite(T))
    if check_car:
        Hk=k_hopping_by_car(K,base)
        assert np.max(np.abs(expm(-beta/M*Hk)-Ek)) < 5e-11
    else:Hk=None
    return dict(n=n,k=k,M=M,d0=d0,D=D,K=K,U=U,beta=beta,base=base,Ek=Ek,
                Hk=Hk,occ=occ,V=V,T=T,occ_up=occ_up,occ_down=occ_down)


def get_powers(Q, M):
    powers=[np.eye(Q.shape[0])]
    for _ in range(M):
        powers.append(Q @ powers[-1])
    return powers


def draw_closed_path_and_field(model,powers,rng):
    M=model['M'];N=model['n'];U=model['U'];dt=model['beta']/M
    Q=model['T'];d=model['d0'];D=model['D']
    diag=np.maximum(np.diag(powers[M]),0)
    root=int(rng.choice(D,p=diag/diag.sum()))
    path=[root]
    for l in range(M-1):
        curr=path[-1]
        weight=Q[:,curr]*powers[M-l-1][root,:]
        s=weight.sum()
        if s<=0:raise ArithmeticError('Nonpositive bridge normalizer')
        path.append(int(rng.choice(D,p=weight/s)))
    z=np.asarray(path,dtype=int)
    counts=model['occ_up'][z]+model['occ_down'][z]
    lam=np.sqrt(dt*U)
    phi=rng.normal(size=(M,N))+(counts-1)*lam[None,:]
    return z,phi


def run_case(name,K,U,beta,M,k,draws,seed, check_car=True):
    model=prepare(K,U,beta,M,k,check_car=check_car)
    Q=model['T'];d=model['D'];powers=get_powers(Q,M)
    ZM=float(np.trace(powers[M]))
    rootweights=np.diag(powers[M])/ZM
    occ_exact=np.dot(rootweights,model['occ_up']+model['occ_down'])
    phi_exact=np.sqrt(beta/M*U)*(occ_exact-1)
    rng=np.random.default_rng(seed)
    phi_acc=np.zeros(len(U));phi_sq_acc=np.zeros(len(U))
    path_count=np.zeros(d)
    for _ in range(draws):
        z,phi=draw_closed_path_and_field(model,powers,rng)
        phi_acc+=phi[0];phi_sq_acc+=phi[0]**2
        path_count[z[0]]+=1
    means=phi_acc/draws
    vars_est=np.maximum(phi_sq_acc/draws-means**2,1e-15)
    z_scores=(means-phi_exact)/np.sqrt(vars_est/draws)
    result=dict(name=name,N=int(K.shape[0]),k=k,M=M,beta=beta,Umax=float(max(U)),
                canonical_dimension=d,partition_trotter=ZM,transfer_min=float(np.min(Q)),
                compound_min=float(np.min(model['Ek'])),exact_phi0_means=np.round(phi_exact[:6],8).tolist(),
                sampled_phi0_means=np.round(means[:6],8).tolist(),
                max_phi_zscore=float(np.max(abs(z_scores))),
                root_tv_empirical=float(np.sum(np.abs(path_count/draws-rootweights))/2),
                draws=draws,seed=seed)
    if d<=100:
        Hk=model['Hk']
        H2=np.kron(Hk,np.eye(len(Hk)))+np.kron(np.eye(len(Hk)),Hk)+np.diag(model['V'])
        exact=float(np.exp(-beta*eigvalsh(H2)).sum())
        qref=expm(-beta/M*(np.kron(Hk,np.eye(len(Hk)))+np.kron(np.eye(len(Hk)),Hk))) @ np.diag(np.exp(-beta/M*model['V']))
        result.update(partition_full_quantum=exact,
                     relative_trotter_error=float(ZM/exact-1),
                     transfer_vs_car_max=float(np.max(np.abs(qref-Q))))
    return result


def closed_path_covariance(K,U,beta,M,phi):
    """Enumerated r=1 path covariance, independent of determinant gradients."""
    n=len(U);E=expm(-beta/M*K);lam=np.sqrt(beta/M*U)
    feats=[];weights=[]
    for path in itertools.product(range(n),repeat=M):
        w=1.
        feat=np.zeros((M,n))
        for l,i in enumerate(path):
            j=path[(l+1)%M]
            w*=E[j,i]
            feat[l,i]=lam[i]
        w*=np.exp(np.sum(phi*feat))
        weights.append(w);feats.append(feat.ravel())
    p=np.array(weights,dtype=float);p/=p.sum()
    F=np.asarray(feats)
    mean=p@F
    cov=((F-mean)*p[:,None]).T@(F-mean)
    hess=np.eye(n*M)-2*cov
    return hess


def canonical_fixed_field_fock_check(K, U, beta, M, k, phi, complex_partner=False):
    """Independent canonical CAR trace vs two exterior-power one-body traces."""
    n=len(K);base=subsets(n,k);d=len(base);lam=np.sqrt(beta/M*U)
    Kup=np.asarray(K,dtype=complex)
    Kdn=Kup.conj()
    Hup=k_hopping_by_car(Kup,base)
    Hdn=k_hopping_by_car(Kdn,base)
    Espin=expm(-beta/M*Kup)
    Bup=np.eye(n,dtype=complex)
    Bdn=np.eye(n,dtype=complex)
    Bfull=np.eye(d*d,dtype=complex)
    Efull=expm(-beta/M*(np.kron(Hup,np.eye(d))+np.kron(np.eye(d),Hdn)))
    occ=np.zeros((d,n),dtype=float)
    for a,S in enumerate(base):occ[a,list(S)]=1
    up=np.repeat(np.arange(d),d);dn=np.tile(np.arange(d),d)
    for l in range(M):
        Aup=Espin@np.diag(np.exp(lam*phi[l]))
        Adn=Espin.conj()@np.diag(np.exp(lam*phi[l]))
        Bup=Aup@Bup; Bdn=Adn@Bdn
        weight=np.exp((occ[up]+occ[dn])@(lam*phi[l]))
        Bfull=(Efull*weight[None,:])@Bfull
    # Extract spin-resolved exterior traces without assuming positivity or reality.
    def tr_comp(B):
        return sum(np.linalg.det(B[np.ix_(S,S)]) for S in base)
    value_det=tr_comp(Bup)*tr_comp(Bdn)
    value_car=np.trace(Bfull)
    err=abs(value_det-value_car)
    assert err < 8e-10*max(1,abs(value_car)),(err,value_car)
    return {'CAR_trace_real':float(value_car.real), 'CAR_trace_imag':float(value_car.imag),
            'determinant_product_real':float(value_det.real),
            'determinant_product_imag':float(value_det.imag),
            'absolute_discrepancy':float(err),
            'single_spin_trace_real':float(tr_comp(Bup).real),
            'single_spin_trace_imag':float(tr_comp(Bup).imag)}


def complex_three_slice_witness():
    n=3;theta=.7;t=.8;mu=.1
    K=np.diag([-mu]*n).astype(complex)
    for i in range(n):
        j=(i+1)%n
        phase=np.exp(1j*theta) if i==n-1 else 1.
        K[i,j]+=-t*phase
        K[j,i]+=-t*np.conj(phase)
    E=expm(-.55*K)
    cycle=E[0,1]*E[1,2]*E[2,0]
    phi=np.array([[.1,-.6,.9],[.75,.8,-.2],[-.33,.4,.72]])
    hs=canonical_fixed_field_fock_check(K,np.array([.9,1.1,.7]),1.65,3,1,phi,complex_partner=True)
    assert abs(cycle.imag)>1e-3 and abs(hs['single_spin_trace_imag'])>1e-3
    assert abs(hs['CAR_trace_imag'])<1e-8
    return {'flux_theta':theta,'oriented_triangle_compound_real':float(cycle.real),
            'oriented_triangle_compound_imag':float(cycle.imag),**hs}


def main():
    p=Path(__file__).resolve().parent.parent
    results=[]
    K=ring_k(3,t=.85,v=[.12,-.07,.05]); U=np.array([1.15,.85,1.45]);beta=.74
    for M in [1,2,3,5,8]:
        results.append(run_case('interacting_3site_one_pair',K,U,beta,M,1,2500,1051+M))
    K2=ring_k(5,t=.76,q=-1,v=np.linspace(-.08,.09,5));U2=np.array([.95,1.15,.8,.9,1.25]);
    for M in [3,5]:
        results.append(run_case('mobius_parity_k2_ring',K2,U2,.69,M,2,2200,2300+M))
    K3=torus_3d((3,3,3),(.31,.21,.28),v=np.linspace(-.09,.09,27));U3=np.linspace(.75,1.35,27)
    results.append(run_case('connected_T3_one_pair',K3,U3,.6,3,1,150,2601,check_car=False))
    # Nontrivial region for arbitrary-M uniform curvature (beta*Umax <1/2).
    Kc=ring_k(3,t=4.8,v=[.0,.04,-.12]);Uc=np.array([.62,.58,.69]);betac=.61
    hc=[]
    for M in [3,5,7]:
        lam=np.sqrt(betac/M*Uc)
        phi=np.random.default_rng(3000+M).normal(size=(M,3))
        H=closed_path_covariance(Kc,Uc,betac,M,phi)
        hc.append(dict(M=M,smallest_eigenvalue=float(np.linalg.eigvalsh(H)[0]),
                       largest_eigenvalue=float(np.linalg.eigvalsh(H)[-1]),
                       proved_lower_bound=1-2*betac*max(Uc)))
        assert np.linalg.eigvalsh(H)[0] >= 1-2*betac*max(Uc)-5e-12
        assert np.linalg.eigvalsh(H)[-1] <= 1+5e-12
    # CAR parity of one noncontractible ring: q=(-1)^(k-1) makes the k-fermion Hamiltonian stoquastic.
    H_good=k_hopping_by_car(K2,subsets(5,2))
    H_bad=k_hopping_by_car(ring_k(5,t=.76,q=1),subsets(5,2))
    off_good=H_good-np.diag(np.diag(H_good))
    off_bad=H_bad-np.diag(np.diag(H_bad))
    assert off_good.max()<=1e-12 and off_bad.max()>.3
    for res in results:
        if res['N']<=5:
            assert res['transfer_vs_car_max']<2e-12
        assert res['transfer_min']>=0
        assert res['max_phi_zscore'] < 5.0, (res['name'],res['M'],res['max_phi_zscore'])
    field_checks={'k1_M3':canonical_fixed_field_fock_check(ring_k(3,t=.85,v=[.12,-.07,.05]),np.array([1.15,.85,1.45]),.74,3,1,np.random.default_rng(345).normal(size=(3,3))),
                  'mobius_k2_M3':canonical_fixed_field_fock_check(K2,U2,.69,3,2,np.random.default_rng(346).normal(size=(3,5))),
                  'complex_phase_M3':complex_three_slice_witness()}
    output=dict(field_checks=field_checks,theorem='Independent exact finite-M auxiliary-field sampler on nonnegative canonical worldline transfers',
                arithmetic_scope='O(M * binomial(N,k)^6) precomputation, O(M*binomial(N,k)^2+M*N) per independent sample; fixed k',
                experimental_cases=results,
                all_M_curvature=hc,
                mobius_parity=dict(k=2,required_q=-1,maximum_good_offdiag=float(off_good.max()),
                                   maximum_wrong_q_offdiag=float(off_bad.max())),
                caution='Connected-T3 sampling certified for k=1, trivial flux/gauge; arbitrary flux retains HS determinant-square positivity but not the positive worldline bridge.')
    target=p/'results'/'all_slice_canonical.json'
    target.write_text(json.dumps(output,indent=2),encoding='utf-8')
    print(json.dumps(dict(cases=[{z:r[z] for z in ['name','N','k','M','max_phi_zscore','partition_trotter']} for r in results],curvature=hc,mobius=output['mobius_parity'],field_checks=field_checks),indent=2))
    print('VERIFIED',target)

if __name__=='__main__':main()
