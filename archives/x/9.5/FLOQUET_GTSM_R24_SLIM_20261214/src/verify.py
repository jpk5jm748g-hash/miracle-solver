#!/usr/bin/env python3
"""Reproducible finite-volume tests for exact Floquet and quasiperiodic theorems.

Uses dense linear algebra, local physical Pauli matrices, and a midpoint-free
adaptive IVP solver.  The finite-volume tests are not used as a proof of
uniform thermodynamic estimates.  Requires numpy >=1.26, scipy >=1.11.
"""
import argparse
import csv
import json
import math
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm
from scipy.integrate import solve_ivp

I = np.eye(2, dtype=complex)
X = np.array([[0,1],[1,0]], dtype=complex)
Y = np.array([[0,-1j],[1j,0]], dtype=complex)
Z = np.diag([1.,-1.]).astype(complex)


def op(n, mapping):
    factors=[mapping.get(q,I) for q in range(n)]
    out=factors[0]
    for p in factors[1:]:
        out=np.kron(out,p)
    return out


def make_model(L=3, Jx=0.7, Jz=1.0, g=0.43, h=0.37, mu=0.25):
    """Two-leg, Möbius seam, rung-count L, 2L spin-1/2's."""
    n=2*L
    dim=2**n
    eye=np.eye(dim, dtype=complex)
    x=[op(n,{q:X}) for q in range(n)]
    z=[op(n,{q:Z}) for q in range(n)]
    H=np.zeros((dim,dim),complex)
    horiz=[]
    for j in range(L):
        for a in range(2):
            u=2*j+a
            v=2*((j+1)%L)+(a if j<L-1 else 1-a)
            horiz.append((u,v))
            H+=Jx*x[u]@x[v]+Jz*z[u]@z[v]
    for j in range(L):
        H+=g*z[2*j]@z[2*j+1]
    for q in range(n):
        H+=h*x[q]+mu*z[q]
    swaps=[]; ks=[]; M=eye.copy()
    for j in range(L):
        u,v=2*j,2*j+1
        swap=(eye+x[u]@x[v]+op(n,{u:Y,v:Y})+z[u]@z[v])/2
        k=(eye-swap)/2
        swaps.append(swap)
        ks.append(k)
        M=M@swap
    K=sum(ks)
    b1=sum(z[2*j] for j in range(L))
    b2=sum(z[2*j+1] for j in range(L))
    b3=sum(z[2*j]@z[2*j+1] for j in range(L))
    local_bound=4*(abs(Jx)+abs(Jz))+abs(g)+2*(abs(h)+abs(mu))
    return dict(L=L, n=n, dim=dim, H=H, M=M, K=K,
                b=[b1,b2,b3], z=z, ks=ks, j=local_bound,
                horiz=horiz)


def rel_fro(A):
    return float(np.linalg.norm(A,'fro')/np.sqrt(A.shape[0]))


def random_state(dim, seed=42):
    rng=np.random.default_rng(seed)
    a=rng.normal(size=dim)+1j*rng.normal(size=dim)
    return a/np.linalg.norm(a)


def expectation(psi,H):
    return float(np.real(np.vdot(psi,H@psi)))


def twist_matrices(m, omega, drive):
    T=2*np.pi/omega
    H,K,B=m['H'],m['K'],m['b'][0]
    eigK,VK=np.linalg.eigh(K)
    beta=lambda t:(drive/omega)*np.sin(omega*t)
    c=lambda t:drive*np.cos(omega*t)
    eigenB=np.real(np.diag(B))
    def W(t):
        return np.diag(np.exp(-1j*beta(t)*eigenB))
    def R(t):
        theta=np.pi*t/T
        E=(VK*np.exp(-1j*theta*eigK))@VK.conj().T
        return W(t)@E
    def ham(t):
        w=W(t)
        r=R(t)
        return r@H@r.conj().T+c(t)*B+(np.pi/T)*w@K@w.conj().T
    return T,R,ham


def qp_matrices(m, frequencies, amplitudes):
    H=m['H']
    Bs=m['b']
    weights=amplitudes/frequencies
    def phase(t):
        return np.array([weights[a]*np.sin(frequencies[a]*t) for a in range(3)])
    def R(t):
        p=phase(t)
        diagonal=sum((p[a]*np.diag(Bs[a]) for a in range(3)))
        return np.diag(np.exp(-1j*diagonal))
    def ham(t):
        r=R(t)
        ctrl=sum((amplitudes[a]*np.cos(frequencies[a]*t)*Bs[a] for a in range(3)))
        return r@H@r.conj().T+ctrl
    return R,ham


def evolve(ham, psi0, end, rtol=3e-10, atol=3e-12):
    def eq(t,y):
        return -1j*ham(t)@y
    sol=solve_ivp(eq,(0,float(end)),psi0,rtol=rtol,atol=atol,
                  method='DOP853')
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:,-1],len(sol.t)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--L',type=int,default=3)
    p.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1]/'results')
    p.add_argument('--skip-noise',action='store_true')
    args=p.parse_args()
    assert 3 <= args.L <= 5, 'Dense tests are designed for 3 <= L <= 5'
    args.out.mkdir(parents=True,exist_ok=True)
    m=make_model(args.L)
    H,M,K=m['H'],m['M'],m['K']
    L=m['L']; omega=12.0; drive=0.6
    T,R,ht=twist_matrices(m,omega,drive)
    psi0=random_state(m['dim'])
    psiT,steps=evolve(ht,psi0,T)
    refT=M@expm(-1j*H*T)@psi0
    psi2T,steps2=evolve(ht,psi0,2*T)
    ref2T=expm(-2j*H*T)@psi0
    r0=R(0); rT=R(T)
    period_error=max(rel_fro(ht(t+T)-ht(t)) for t in [0.07*T,0.32*T,0.83*T])
    phase_omega=np.array([11.,11.*np.sqrt(2),11.*np.sqrt(3)])
    amps=np.array([0.7,0.5,0.3])
    Rq,hq=qp_matrices(m,phase_omega,amps)
    tq=1.31
    psiq,stepsq=evolve(hq,psi0,tq)
    refq=Rq(tq)@expm(-1j*H*tq)@psi0
    energy0=expectation(psi0,H)
    q_e=expectation(psiq,H)
    q_delta=abs(q_e-energy0)/L
    q_bound=2*m['j']*np.sum(np.abs(amps/phase_omega))
    # Explicit local-norm upper bound, no finite-size diagonalization required
    # for its proof. Its numerical value is only a reproducibility check.
    checks={
      'dim':m['dim'], 'rungs':L,'omega':omega,'period':T,
      'scipy_version':scipy.__version__,
      'local_interaction_bound_j':m['j'],
      'H_hermiticity_spectral':float(np.linalg.norm(H-H.conj().T,ord=2)),
      'M_unitarity_spectral':float(np.linalg.norm(M.conj().T@M-np.eye(m['dim']),ord=2)),
      'M2_identity_spectral':float(np.linalg.norm(M@M-np.eye(m['dim']),ord=2)),
      'HM_commutator_spectral':float(np.linalg.norm(H@M-M@H,ord=2)),
      'R0_identity_fro':rel_fro(r0-np.eye(m['dim'])),
      'RT_equals_swap_fro':rel_fro(rT-M),
      'H_periodicity_fro':period_error,
      'twist_ivp_one_period_state_error':float(np.linalg.norm(psiT-refT)),
      'twist_ivp_two_period_state_error':float(np.linalg.norm(psi2T-ref2T)),
      'twist_energy_density_drift_two_period':abs(expectation(psi2T,H)-energy0)/L,
      'qp_incommensurate_frequencies':list(phase_omega),
      'qp_ivp_exact_reducibility_state_error':float(np.linalg.norm(psiq-refq)),
      'qp_lab_energy_density_drift':q_delta,
      'qp_uniform_energy_density_bound':float(q_bound),
      'qp_exact_rotating_energy_density_drift':abs(expectation(psiq,Rq(tq)@H@Rq(tq).conj().T)-energy0)/L,
      'twist_ivp_steps':steps, 'twist_two_period_ivp_steps':steps2, 'qp_ivp_steps':stepsq
    }
    # Independent local-frequency moment check (not a thermodynamic proof).
    beta=0.7
    ev, vv=np.linalg.eigh(H)
    weights=np.exp(-beta*(ev-ev.min()))
    weights=weights/weights.sum()
    B_local=m['z'][0]
    B_energy=vv.conj().T@B_local@vv
    dE=ev[:,None]-ev[None,:]  # row n (target) minus column m (source)
    pos_mask=(dE>=4.0)
    spectral_weight=float(np.sum((np.abs(B_energy)**2)*weights[None,:]*pos_mask))
    cr=B_local.copy()
    ad_ratios=[]
    for r in range(1,4):
        cr=H@cr-cr@H
        factorial=math.factorial(r)
        ad_ratios.append(float(np.linalg.norm(cr,ord=2)/((2*m['j'])**r*factorial)))
    checks['local_spectral_tail_nu4_beta0p7']=spectral_weight
    checks['local_adjoint_bound_ratios_orders_1_2_3']=ad_ratios
    assert max(ad_ratios)<=1+1e-10
    assert spectral_weight<=1+1e-10

    assert checks['HM_commutator_spectral']<1e-11
    assert checks['RT_equals_swap_fro']<1e-11
    assert checks['H_periodicity_fro']<1e-10
    assert checks['twist_ivp_one_period_state_error']<2e-7
    assert checks['twist_ivp_two_period_state_error']<2e-7
    assert checks['qp_ivp_exact_reducibility_state_error']<2e-7
    assert q_delta <= q_bound+1e-10

    if not args.skip_noise:
        sigma=0.04; tau=0.30
        nt=100
        tgrid=np.linspace(0,2*T,nt+1)
        rng=np.random.default_rng(20261112)
        xis=np.zeros((nt+1,L))
        xis[0]=sigma*rng.standard_normal(L)
        a=np.exp(-(tgrid[1]-tgrid[0])/tau)
        for i in range(nt):
            xis[i+1]=a*xis[i]+sigma*np.sqrt(1-a*a)*rng.standard_normal(L)
        Bjs=[m['z'][2*j] for j in range(L)]
        def noisy_h(t):
            xi=np.array([np.interp(t,tgrid,xis[:,j]) for j in range(L)])
            return ht(t)+sum((xi[j]*Bjs[j] for j in range(L)))
        psin,stepsn=evolve(noisy_h,psi0,2*T,rtol=2e-9,atol=1e-11)
        delta=abs(expectation(psin,H)-energy0)/L
        # Integral absolute value of piecewise-linear interpolant, exact on each segment.
        def abs_linear_integral(a,b,dt):
            if a*b>=0: return 0.5*(abs(a)+abs(b))*dt
            return 0.5*dt*(a*a+b*b)/(abs(a)+abs(b))
        intabs=sum(abs_linear_integral(xis[i,j],xis[i+1,j],tgrid[1]-tgrid[0])
                   for i in range(nt) for j in range(L))
        pathbound=2*m['j']*intabs/L
        checks['noise_pathwise_energy_density_drift']=float(delta)
        checks['noise_pathwise_integral_bound']=float(pathbound)
        checks['noise_stationary_sigma']=sigma
        checks['noise_pathwise_ivp_steps']=stepsn
        assert delta <= pathbound+1e-5, (delta,pathbound)

    jsonfile=args.out/'verification.json'
    jsonfile.write_text(json.dumps(checks,indent=2,ensure_ascii=False)+'\n')
    rows=[{'metric':k,'value':(json.dumps(v) if isinstance(v,list) else v)} for k,v in checks.items()]
    with (args.out/'verification.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,['metric','value']); writer.writeheader(); writer.writerows(rows)
    print(json.dumps(checks,indent=2))

if __name__=='__main__':
    main()
