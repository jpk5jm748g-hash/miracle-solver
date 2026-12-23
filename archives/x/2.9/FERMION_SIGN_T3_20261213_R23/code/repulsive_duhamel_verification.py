#!/usr/bin/env python3
"""Independent verification: repulsive PH pairing and weak-total-coupling estimator.
No reliance on auxiliary-field code from prior work. Standard NumPy/SciPy.
"""
import argparse, json, math, time
from pathlib import Path
import numpy as np
from scipy.linalg import expm

def fermion_operators(n):
    d=1<<n
    c=[]
    for x in range(n):
        mat=np.zeros((d,d),complex)
        for bits in range(d):
            if bits&(1<<x):
                sign=(-1)**(int(bits&((1<<x)-1)).bit_count())
                mat[bits^(1<<x),bits]=sign
        c.append(mat)
    return c

def second_quantize_onebody(K, c):
    return sum(K[x,y]*c[x].conj().T@c[y] for x in range(len(c)) for y in range(len(c)))

def kinetic_matrix():
    # Complex 4-cycle with a uniform Peierls phase, same-sublattice chords,
    # and real nonzero staggered potentials (compensated between spins).
    n=4
    A=np.diag([.12,-.08,.05,-.09]).astype(complex)
    for x in range(n):
        y=(x+1)%n
        A[x,y]=-0.41*np.exp(1j*0.17)
        A[y,x]=A[x,y].conjugate()
    A[0,2]=0.16*np.exp(1j*0.22); A[2,0]=A[0,2].conjugate()
    A[1,3]=-0.11*np.exp(-1j*0.19); A[3,1]=A[1,3].conjugate()
    D=np.diag([1,-1,1,-1])
    B=-D@A@D
    return A,B,D

def dqmc_det(Bmat, fields, lambdas, tau):
    F=np.eye(Bmat.shape[0],dtype=complex)
    T=expm(-tau*Bmat)
    for s in fields:
        F=(T@np.diag(np.exp(lambdas*s)))@F
    return np.linalg.det(np.eye(len(Bmat))+F)

def test_repulsive():
    A,B,D=kinetic_matrix(); U=np.array([.7,.9,.8,.6]); beta=0.83; M=2; tau=beta/M; lam=np.arccosh(np.exp(tau*U/2))
    n=len(A); c=fermion_operators(n); f=len(c[0]); eye=np.eye(f)
    Hup=second_quantize_onebody(A,c); Hdown=second_quantize_onebody(B,c)
    Nops=[c[x].conj().T@c[x] for x in range(n)]
    H0=np.kron(Hup,eye)+np.kron(eye,Hdown)
    V=sum(U[x]*np.kron(Nops[x]-.5*eye,Nops[x]-.5*eye) for x in range(n))
    Z_exact=np.exp(-beta*np.linalg.eigvalsh(H0+V)).sum()
    T=expm(-tau*H0)@expm(-tau*V)
    Z_trot=np.trace(np.linalg.matrix_power(T,M)).real
    C=np.exp(-beta*U.sum()/4)/2**(n*M)
    Z_aux=0j; Z_pair=0.; max_pairerr=0.; negative_count=0; min_weight=float('inf')
    for pattern in range(1<<(n*M)):
        s=np.array([1 if (pattern>>j)&1 else -1 for j in range(n*M)],float).reshape(M,n)
        du=dqmc_det(A,s,lam,tau)
        dd=dqmc_det(B,-s,lam,tau)
        S=float(np.sum(s*lam))
        pair=np.exp(-beta*np.trace(B).real-S)*abs(du)**2
        raw=du*dd
        Z_aux+=C*raw; Z_pair+=C*pair
        max_pairerr=max(max_pairerr,abs(raw-pair)/max(1,abs(pair)))
        negative_count+=int(pair<0)
        min_weight=min(min_weight,pair)
    return {'n':n,'M':M,'beta':beta,'U':U.tolist(),'spectral_Z':float(Z_exact),'fock_trotter_Z':float(Z_trot),
            'aux_direct':{'real':float(Z_aux.real),'imag':float(Z_aux.imag)},'aux_paired':float(Z_pair),
            'max_configuration_pair_rel_error':float(max_pairerr), 'fock_vs_aux_relative_error':float(abs(Z_trot-Z_pair)/Z_trot),
            'min_configuration_raw_paired_weight':float(min_weight), 'num_fields':int(2**(n*M)),
            'flux_phase_per_hopping':.17, 'has_same_sublattice_hopping':True,
            'A_norm_hermiticity':float(np.linalg.norm(A-A.conj().T)),
            'down_charge_conjugation_error':float(np.linalg.norm(B+D@A@D))},A,B,H0,V

def parity_correlator(A,B,times,sites,beta):
    n=A.shape[0]
    ordered=np.argsort(times)
    t=np.asarray(times)[ordered]
    x=np.asarray(sites)[ordered]
    detprod=1.+0j
    for K in (A,B):
        mat=np.eye(n,dtype=complex)
        old=0.
        for ti,xi in zip(t,x):
            mat=expm(-(ti-old)*K)@mat
            S=np.eye(n,dtype=complex); S[int(xi),int(xi)]=-1
            mat=S@mat
            old=float(ti)
        mat=expm(-(beta-old)*K)@mat
        detprod*=np.linalg.det(np.eye(n)+mat)/np.linalg.det(np.eye(n)+expm(-beta*K))
    return detprod

def test_poisson(A,B,H0,V,seed=20261118,samples=3500):
    rng=np.random.default_rng(seed); n=len(A); beta=0.83
    U=np.array([.07,.09,.08,.06]); q=U.sum()/4; a=beta*q
    Vsmall=V*0
    c=fermion_operators(n); f=len(c[0]); eye=np.eye(f)
    for x in range(n):
        n_op=c[x].conj().T@c[x]
        Vsmall+=U[x]*np.kron(n_op-.5*eye,n_op-.5*eye)
    logZ0=np.log(np.linalg.det(np.eye(n)+expm(-beta*A))).real+np.log(np.linalg.det(np.eye(n)+expm(-beta*B))).real
    exact_ratio=np.exp(-beta*np.linalg.eigvalsh(H0+Vsmall)).sum()/np.exp(logZ0)
    vals=[]; max_abs_g=0.; kcounts={}
    for j in range(samples):
        k=int(rng.poisson(a)); kcounts[k]=kcounts.get(k,0)+1
        times=rng.uniform(0,beta,k)
        sites=rng.choice(n,size=k,p=U/U.sum())
        g=parity_correlator(A,B,times,sites,beta)
        max_abs_g=max(max_abs_g,abs(g))
        vals.append((np.exp(a)*(-1)**k*g).real)
    arr=np.asarray(vals)
    mean=float(arr.mean());stderr=float(arr.std(ddof=1)/math.sqrt(samples))
    q_bounds=(float(np.exp(-a)),float(np.exp(a)))
    return {'samples':samples,'beta':beta,'q':float(q),'a_beta_q':float(a), 'Z_over_Z0_direct':float(exact_ratio),
            'Z_over_Z0_MC':mean, 'stderr':stderr,'MC_z_score':float((mean-exact_ratio)/stderr),
            'proved_ratio_bounds':q_bounds,'max_abs_g':float(max_abs_g),'k_histogram':kcounts}

def main():
    args=argparse.ArgumentParser();args.add_argument('--samples',type=int,default=3500);args.add_argument('--output',default=None); a=args.parse_args()
    r,A,B,H0,V=test_repulsive(); p=test_poisson(A,B,H0,V,samples=a.samples)
    report={'repulsive_paired_positive_DQMC':r,'poisson_weak_coupling_FPRAS':p}
    print(json.dumps(report,indent=2,ensure_ascii=False))
    if a.output: Path(a.output).write_text(json.dumps(report,indent=2)+'\n')
    assert r['fock_vs_aux_relative_error']<2e-11 and r['max_configuration_pair_rel_error']<1e-11
    assert p['max_abs_g']<=1+1e-10 and p['proved_ratio_bounds'][0]<=p['Z_over_Z0_direct']<=p['proved_ratio_bounds'][1]
    assert abs(p['MC_z_score'])<5

if __name__=='__main__':main()
