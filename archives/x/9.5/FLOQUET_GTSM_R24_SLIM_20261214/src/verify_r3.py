#!/usr/bin/env python3
"""R3: independent checks of the symmetric swap echo and finite-width pulses.

Only finite-dimensional floating-point tests; all volume-uniform bounds are
proved symbolically in the article.  Requires numpy and scipy; fixed seed.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from verify import make_model, random_state, expectation, rel_fro

ROOT = Path(__file__).resolve().parents[1]


def ideal_profile(t, T, eps):
    x = t / T
    if x <= 0.25:
        return eps, eps * T * x, eps * T*T*x*x / 2
    if x <= 0.75:
        return -eps, eps * T * (0.5 - x), eps * T*T*(x/2 - x*x/2 - 1/16)
    return eps, eps*T*(x - 1), eps*T*T*(1-x)**2 / 2


def echo_constant(j, eps, b=1.0):
    J=j+eps*b
    return 15*eps*b*j*j*J+3*eps*eps*b*b*j*J


def pulse_correction(j, eps, T, delta, b=1.0):
    J=j+eps*b
    return delta*(48*J*j+72*eps*J*b*j*T+180*eps*J*b*j*j*T*T+
                  54*eps*eps*J*b*b*j*T*T)


def physical_theta(t, T, delta):
    """Accumulated rotation, three consecutive pi ramps per cycle.

    First: [T/4,T/4+delta]. Second: [3T/4,3T/4+delta].
    Third: [T-delta,T].  This control is T-periodic in its derivative.
    """
    if t < 0: raise ValueError('nonnegative t only')
    n=int(np.floor(t/T))
    s=t-n*T
    if np.isclose(s, 0, atol=1e-13*T): s=0.
    if s < 0.25*T: part=0.
    elif s < 0.25*T+delta: part=np.pi*(s-0.25*T)/delta
    elif s < 0.75*T: part=np.pi
    elif s < 0.75*T+delta: part=np.pi*(1+(s-0.75*T)/delta)
    elif s < T-delta: part=2*np.pi
    else: part=np.pi*(2+(s-(T-delta))/delta)
    return n*3*np.pi+part


def pulse_derivative(t,T,delta):
    s=t%T
    on=(0.25*T<s<0.25*T+delta) or (0.75*T<s<0.75*T+delta) or (T-delta<s<T)
    return np.pi/delta if on else 0.


def propagate_segments(H_list,durations,psi):
    for H,d in zip(H_list,durations):
        psi=expm(-1j*H*d)@psi
    return psi


def integrate_parts_test(H, D, psi0, eps, omega):
    """Continuous-time exact twice-integration-by-parts identity via quad."""
    T=2*np.pi/omega; q=T/4
    H_plus=H+eps*D; H_minus=H-eps*D
    C=1j*(D@H-H@D)
    A=1j*(H@C-C@H)
    B=1j*(D@C-C@D)
    grids=[0,q,3*q,T]
    branches=[H_plus,H_minus,H_plus]
    psi_starts=[psi0]
    for Ha,t0,t1 in zip(branches,grids[:-1],grids[1:]):
        psi_starts.append(expm(-1j*Ha*(t1-t0))@psi_starts[-1])
    left=expectation(psi_starts[-1],H)-expectation(psi0,H)
    vals=[]; comp=[]
    for idx,(Ha,t0,t1) in enumerate(zip(branches,grids[:-1],grids[1:])):
        ev,V=np.linalg.eigh(Ha)
        coords=V.conj().T@psi_starts[idx]
        ia=1j*(Ha@A-A@Ha)
        ib=1j*(Ha@B-B@Ha)
        def integ(t):
            _,F,P=ideal_profile(t,T,eps)
            state=V@(coords*np.exp(-1j*ev*(t-t0)))
            # all commutators are Hermitian, so the expected integrand is real
            return float(np.real(np.vdot(state, (P*ia+0.5*F*F*ib)@state)))
        val,err=quad(integ,t0,t1,epsabs=1e-13,epsrel=1e-12,limit=100)
        vals.append(val); comp.append(err)
    right=sum(vals)
    gap=abs(left-right)
    assert gap < 3e-10,(left,right,gap)
    return dict(omega=omega, direct_change=left, double_integral=right,
                absolute_gap=gap,quadrature_errors=comp,
                F0=0.,FT=0.,P0=0.,PT=0.,
                primitive_norm_integral=eps*T**3/32,
                first_primitive_square_integral=eps**2*T**3/48)


def integrate_segmented(ham, psi0, segments, rtol=4e-11, atol=1e-13):
    psi=psi0.copy(); counts=[]
    for t0,t1 in zip(segments[:-1],segments[1:]):
        def rhs(t,y):return -1j*ham(t)@y
        sol=solve_ivp(rhs,(t0,t1),psi,rtol=rtol,atol=atol,method='DOP853')
        assert sol.success,sol.message
        psi=sol.y[:,-1]
        counts.append(len(sol.t))
    return psi,counts


def finite_width_tests(m,psi0,eps,omega=32.0):
    H=m['H']; M=m['M']; K=m['K']; L=m['L']; j=m['j']
    T=2*np.pi/omega
    D=.5*sum(m['z'][2*r]-m['z'][2*r+1] for r in range(L))
    E=eps*D
    eigK,VK=np.linalg.eigh(K)
    ideal_one=M@expm(-1j*(H+E)*T/4)@expm(-1j*(H-E)*T/2)@expm(-1j*(H+E)*T/4)
    finite_rows=[]
    for frac in (0.02,0.045):
        delta=frac*T
        def R(t):
            th=physical_theta(t,T,delta)
            return (VK*np.exp(-1j*th*eigK))@VK.conj().T
        def Hrot(t):
            r=R(t)
            return r.conj().T@(H+E)@r
        def Hlab(t):
            return H+E+pulse_derivative(t,T,delta)*K
        segments=[0.,T/4,T/4+delta,3*T/4,3*T/4+delta,T-delta,T]
        # rotating frame (no strong drive) and direct laboratory integration
        p_rot,rotsteps=integrate_segmented(Hrot,psi0,segments)
        p_lab,labsteps=integrate_segmented(Hlab,psi0,segments)
        p_from_rot=R(T)@p_rot
        frame_gap=float(np.linalg.norm(p_lab-p_from_rot))
        assert frame_gap < 1.5e-8,frame_gap
        assert rel_fro(R(T)-M)<1e-12
        drift=abs(expectation(p_lab,H)-expectation(psi0,H))/L
        upper=echo_constant(j,eps)*T**3+pulse_correction(j,eps,T,delta)
        assert drift<=upper+1e-8
        # the lab Hamiltonian has local strength <=j+eps+pi/delta on each pulse
        finite_rows.append({'fraction_width':frac,'pulse_width':delta,
                            'pulse_max_local_control':np.pi/delta,
                            'energy_density_change':drift,
                            'certified_one_period_upper':upper,
                            'frame_state_error':frame_gap,
                            'lab_ivp_steps':labsteps,'rot_ivp_steps':rotsteps})
    return dict(omega=omega,one_cycle=finite_rows)



def noise_echo_test(m,psi0,eps,omega=24.0):
    """One actual Gaussian OU sample, continuous interpolated paths, ideal kicks.

    An interpolated OU skeleton is Gaussian but is not a continuous-time OU
    process between grid nodes; the pathwise theorem needs no OU assumption.
    """
    H=m['H']; M=m['M']; j=m['j']; L=m['L']
    D=.5*sum(m['z'][2*r]-m['z'][2*r+1] for r in range(L))
    T=2*np.pi/omega
    tmax=2*T
    sigma=0.04; gamma=3.2; nstep=360
    tgrid=np.linspace(0,tmax,nstep+1)
    dt=tgrid[1]-tgrid[0]
    rng=np.random.default_rng(20261116)
    xi=np.zeros((L,nstep+1),float)
    xi[:,0]=sigma*rng.standard_normal(L)
    a=np.exp(-gamma*dt)
    for i in range(nstep):
        xi[:,i+1]=a*xi[:,i]+sigma*np.sqrt(1-a*a)*rng.standard_normal(L)
    probes=[m['z'][2*r] for r in range(L)]
    def ham(t):
        vals=[np.interp(t,tgrid,xi[r,:]) for r in range(L)]
        return H+eps*D+sum(vals[r]*probes[r] for r in range(L))
    cut=[0.,T/4,3*T/4,T,T+T/4,T+3*T/4,2*T]
    psi=psi0.copy(); steps=[]
    for t0,t1 in zip(cut[:-1],cut[1:]):
        psi,counts=integrate_segmented(ham,psi,[t0,t1],rtol=3e-10,atol=2e-12)
        steps+=counts
        psi=M@psi
    energy=abs(expectation(psi,H)-expectation(psi0,H))/L
    def abs_int(a,b,dt):
        if a*b>=0:return .5*(abs(a)+abs(b))*dt
        return .5*dt*(a*a+b*b)/(abs(a)+abs(b))
    integral=sum(abs_int(xi[r,i],xi[r,i+1],dt)
                 for r in range(L) for i in range(nstep))
    W=2*j+3*eps*j*T+6*eps*j*j*T*T+2.25*eps*eps*j*T*T
    deterministic=echo_constant(j,eps)*T*T*tmax
    path_bound=deterministic+W*integral/L
    assert energy <=path_bound+1e-8,(energy,path_bound)
    return {'omega':omega,'tmax':tmax,'sigma':sigma,'gamma':gamma,
            'noise_type':'piecewise-linear interpolation of stationary OU skeleton',
            'skeleton_nodes':nstep+1,'seed':20261116,
            'two_cycle_energy_density_drift':energy,
            'two_cycle_pathwise_upper':path_bound,
            'noise_average_absolute_path_integral':integral/L,
            'integrator_steps':steps,
            'note':'A single sample does not validate a probability statement.'}

def main():
    m=make_model(3)
    H=m['H']; M=m['M']; L=m['L']; j=m['j']
    psi0=random_state(m['dim'],seed=20261116)
    eps=0.3
    D=.5*sum(m['z'][2*r]-m['z'][2*r+1] for r in range(L))
    E=eps*D
    ident=np.eye(m['dim'],dtype=complex)
    assert np.linalg.norm(M@H-H@M,ord=2)<1e-12
    assert np.linalg.norm(M@D@M + D,ord=2)<1e-12
    assert np.linalg.norm(M@M-ident,ord=2)<1e-12
    results={'version':'R3','rungs':L,'qubits':m['n'],
            'j_local_bound':j,'epsilon':eps,
            'symmetry_commutator_opnorm':float(np.linalg.norm(M@H-H@M,ord=2)),
            'swap_odd_opnorm':float(np.linalg.norm(M@D@M+D,ord=2)),
            'echo_rate_prefactor':echo_constant(j,eps),
            'frequency_scan':[]}
    for omega in (12.,24.,48.,96.,192.,384.):
        T=2*np.pi/omega
        p=expm(-1j*(H+E)*T/4)
        mstep=expm(-1j*(H-E)*T/2)
        ideal_one=M@p@mstep@p
        # The direct laboratory kick circuit has 3 kicks and a *static* error E
        direct=M@p@M@expm(-1j*(H+E)*T/2)@M@p
        circuit_gap=rel_fro(ideal_one-direct)
        assert circuit_gap<1e-12,circuit_gap
        state=psi0.copy()
        rows=[]
        for n in (1,2,4):
            evolved=np.linalg.matrix_power(ideal_one,n)@psi0
            change=abs(expectation(evolved,H)-expectation(psi0,H))/L
            bound=echo_constant(j,eps)*T*T*(n*T)
            assert change<=bound+1e-10,(omega,n,change,bound)
            rows.append({'cycles':n,'energy_density_abs_change':change,
                         'volume_independent_upper':bound})
        results['frequency_scan'].append({'omega':omega,'T':T,
            'lab_vs_rotating_circuit_fro':circuit_gap,
            'one_period_rate_abs':rows[0]['energy_density_abs_change']/T,
            'two_period_rate_abs':rows[1]['energy_density_abs_change']/(2*T),
            'cycles':rows})
    results['double_integration_identity']=integrate_parts_test(H,D,psi0,eps,omega=22.)
    results['finite_width']=finite_width_tests(m,psi0,eps,omega=32.)
    results['noisy_echo_path']=noise_echo_test(m,psi0,eps,omega=24.)
    output=ROOT/'results'/'verification_r3.json'; output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2))

if __name__=='__main__': main()
