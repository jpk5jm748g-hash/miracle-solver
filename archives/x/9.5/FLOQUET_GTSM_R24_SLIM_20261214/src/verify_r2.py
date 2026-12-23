#!/usr/bin/env python3
"""Independent R2 numerical cross-checks (not validated numerics).

Reuses the independently assembled qubit Hamiltonian from verify.py.
Tests: scalar-harmonic O(omega^-2) drift, its twice-integrated energy
identity, physical parity echo vs rotating-frame propagation, exact
OU integrated variance, ensemble dephasing, and covariance-norm ledger.
No numerical test is used in place of a uniform-in-volume proof.
"""
import json
import math
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import solve_ivp, simpson, quad
from scipy.linalg import expm
from verify import make_model, op, X, random_state, expectation, evolve, twist_matrices, rel_fro

ROOT=Path(__file__).resolve().parents[1]


def harmonic_tests(m, initial, amp=0.6):
    H=m['H']; L=m['L']; dim=m['dim']; j=m['j']; n=m['n']
    D=sum(op(n,{2*r:X}) for r in range(L))
    b=1.0
    C=1j*(D@H-H@D)
    A=1j*(H@C-C@H)
    B=1j*(D@C-C@D)
    predicted_rate_prefactor=(480*amp*b*j*j*(j+amp*b)+72*amp*amp*b*b*j*(j+amp*b))
    rows=[]
    for omega in (12.0,24.0,48.0,96.0,192.0,384.0):
        T=2*np.pi/omega
        def ham(t): return H+amp*np.cos(omega*t)*D
        psiT,steps=evolve(ham,initial,T,rtol=1e-11,atol=2e-13)
        delta=abs(expectation(psiT,H)-expectation(initial,H))/L
        bound=predicted_rate_prefactor*T/omega**2
        assert delta < bound+1e-9
        rows.append({'omega':omega,'period':T,'energy_density_change':delta,
                     'one_cycle_upper_bound':bound,'ratio_change_over_T_cubed':delta/T**3,
                     'ivp_steps':steps})
    # Independently test the exact double integration-by-parts identity,
    # not only its (quite conservative) local-operator-norm upper bound.
    omega=18.0; T=2*np.pi/omega
    def ham(t): return H+amp*np.cos(omega*t)*D
    def rhs(t,y): return -1j*ham(t)@y
    sol=solve_ivp(rhs,(0,T),initial,rtol=2e-11,atol=1e-13,method='DOP853',dense_output=True)
    assert sol.success
    grid=np.linspace(0,T,1801)
    # Commutator operators in the exact identity are all Hermitian.
    assert np.linalg.norm(C-C.conj().T,'fro') < 1e-9
    assert np.linalg.norm(A-A.conj().T,'fro') < 1e-9
    assert np.linalg.norm(B-B.conj().T,'fro') < 1e-9
    obs=[]
    for t in grid:
        psi=sol.sol(t)
        Ht=ham(t)
        F=amp*np.sin(omega*t)/omega
        P=amp*(1-np.cos(omega*t))/omega**2
        commA=1j*(Ht@A-A@Ht)
        commB=1j*(Ht@B-B@Ht)
        obs.append(P*expectation(psi,commA)+0.5*F**2*expectation(psi,commB))
    right=simpson(np.array(obs),x=grid)
    left=expectation(sol.y[:,-1],H)-expectation(initial,H)
    identity_gap=abs(left-right)
    assert identity_gap < 5e-8,(left,right,identity_gap)
    return {'coupling_operator':'D=sum_r X_(r,0)', 'drive_amplitude':amp,
            'bound_numerator':predicted_rate_prefactor,
            'harmonic_scan':rows,'double_ibp_test':{'omega':omega,'left_delta_energy':left,
            'right_quadrature':float(right),'absolute_gap':identity_gap,
            'quadrature_grid_points':len(grid)} }


def echo_tests(m, initial, epsilon=0.3):
    H=m['H']; L=m['L']; z=m['z']; M=m['M']; j=m['j']
    E=0.5*epsilon*sum(z[2*r]-z[2*r+1] for r in range(L))
    assert np.linalg.norm(M@E@M+E,'fro')<2e-12
    rows=[]
    for omega in (12.0,24.0,48.0):
        T,R,ht=twist_matrices(m,omega,0.0)
        def Et(t):
            rr=R(t)
            return rr.conj().T@E@rr
        def lab(t):return ht(t)+E
        def rot(t):return H+Et(t)
        tf=2*T
        psi_lab,steps_lab=evolve(lab,initial,tf,rtol=1e-10,atol=1e-12)
        psi_rot,steps_rot=evolve(rot,initial,tf,rtol=1e-10,atol=1e-12)
        frame_gap=float(np.linalg.norm(psi_lab-R(tf)@psi_rot))
        anti_gap=max(rel_fro(Et(s+T)+Et(s)) for s in (0.07*T,0.31*T,0.92*T))
        drift=abs(expectation(psi_lab,H)-expectation(initial,H))/L
        bound=160*j*epsilon*(j+epsilon)*T*tf
        assert frame_gap<2e-7
        assert anti_gap<1e-11
        assert drift<=bound+1e-9
        rows.append({'omega':omega,'two_period_duration':tf,'echo_energy_density_drift':drift,
                     'bound_two_period':bound,'rotating_lab_state_gap':frame_gap,
                     'antiperiodicity_operator_fro':anti_gap,
                     'lab_ivp_steps':steps_lab,'rot_ivp_steps':steps_rot})
    return {'epsilon':epsilon, 'E_symmetry_minus_norm':float(np.linalg.norm(M@E@M+E,'fro')),
            'echo_scan':rows}


def ou_tests():
    sigma=0.25; gamma=2.0; t=1.3; q=2.3
    variance=(2*sigma**2/gamma**2)*(gamma*t-1+np.exp(-gamma*t))
    integrate_cov=2*sigma**2*quad(lambda u:(t-u)*np.exp(-gamma*u),0,t,epsabs=1e-13)[0]
    assert abs(variance-integrate_cov)<1e-12
    expected=np.exp(-0.5*q*q*variance)
    # OU sample path discretization is approximate; it independently
    # checks consistency of the continuous-time Gaussian characteristic.
    samples=3500; steps=900; dt=t/steps
    rng=np.random.default_rng(20261115)
    xi=sigma*rng.standard_normal(samples)
    integ=np.zeros(samples)
    a=np.exp(-gamma*dt)
    step_sigma=sigma*np.sqrt(1-a*a)
    for _ in range(steps):
        nxt=a*xi+step_sigma*rng.standard_normal(samples)
        integ+=0.5*dt*(xi+nxt)
        xi=nxt
    observed=np.mean(np.exp(-1j*q*integ))
    gap=abs(observed-expected)
    assert gap < 0.035, (observed,expected,gap)
    # Finite-time OU concentration envelope, alpha=1% and given 6-qubit j
    alpha=0.01; j=8.47; b=1; gamma_conc=1/0.3; sigma_conc=0.04; tc=1.
    envelopes=[]
    for L in (3,6,12,48,192):
        meanF=sigma_conc*np.sqrt(2/np.pi)*tc
        radius=2*sigma_conc*np.sqrt(tc*np.log(1/alpha)/(gamma_conc*L))
        energy_envelope=2*j*b*(meanF+radius)
        envelopes.append({'rungs':L,'mean_F':float(meanF),'radius_F':float(radius),
                          'energy_density_99pct_upper':float(energy_envelope)})
    return {'global_aligned_ou_sigma':sigma,'gamma':gamma,'time':t,
            'variance_exact':variance,'variance_by_covariance_integral':integrate_cov,
            'dephasing_energy_gap_q':q,'dephasing_exact':float(expected),
            'dephasing_mc_real':float(observed.real),'dephasing_mc_imag':float(observed.imag),
            'dephasing_mc_abs_gap':float(gap),'mc_paths':samples,'mc_grid_steps':steps,
            'concentration_envelopes_99pct':envelopes}


def main():
    m=make_model(3)
    initial=random_state(m['dim'],seed=42)
    results={'r2_theory_version':'R2', 'model_rungs':3, 'sites':6,
             'harmonic':harmonic_tests(m,initial),
             'echo':echo_tests(m,initial),
             'gaussian_ou':ou_tests()}
    out=ROOT/'results'/'verification_r2.json'
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))

if __name__=='__main__':main()
