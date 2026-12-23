#!/usr/bin/env python3
"""R44: exact symmetry identities, Lie-product bounds, and reproducible small-matrix echo check.
These are reference/finite-dimensional results, NOT Maxwell hardware simulations.
"""
import json, math, os
from pathlib import Path
import numpy as np
from scipy.constants import e, epsilon_0, hbar, m_e
from scipy.linalg import eigh, norm
ROOT=Path(__file__).resolve().parent
old=json.loads((ROOT/'control_optimization.json').read_text())
u=np.asarray(old['controls'], float)
assert len(u)==64 and abs(u.sum())<1e-10
R=20e-6; a=1e-6; s=a; r0=0.1*a
omega=hbar/(m_e*R*R)
EC=e*e/(4*math.pi*epsilon_0*a)
c1=abs(json.loads((ROOT/'box_poisson.json').read_text())['runs'][-1]['c1_real'])
# c1 is the N=320 finite-grid estimate, not an exact continuum coefficient.
k=c1*EC/(2*hbar)
kappa=k/omega
T=old['T_seconds']; dt=T/64
D=np.diag([0.,0.,1.]); V=np.array([[0.,1.,0.],[1.,0.,1.],[0.,1.,0.]])
S=np.diag([-1.,1.,-1.]); J=np.array([[0.,0.,1.],[0.,1.,0.],[1.,0.,0.]])
assert np.allclose(S@V@S,-V) and np.allclose(S@D@S,D)
C=norm(omega*k*(D@V-V@D),2)
assert np.isclose(C,omega*k)
Mplus=omega*D+k*V; Mminus=omega*D-k*V
vals_plus,vec_plus=eigh(Mplus); vals_minus,vec_minus=eigh(Mminus)

def evol(lam,vec,t):
    return (vec*np.exp(-1j*lam*t))@vec.conj().T

def make_target(branch):
    out=np.eye(3,dtype=complex)
    for x in u:
        H=omega*D+branch*omega*x*V
        lam,vec=eigh(H)
        out=evol(lam,vec,dt)@out
    return out
Utarget_plus=make_target(+1); Utarget_minus=make_target(-1)
p=(1+u/kappa)/2
assert np.all(p>0) and np.all(p<1)
segments=[]
for N in [1,4,16,64,256,1024,4096,65536,1048576,16777216]:
    result=[]
    for branch in (+1,-1):
        out=np.eye(3,dtype=complex)
        for pj in p:
            # A half-cycle: fixed physical conditional Coulomb branch, B: toggled by ideal instantaneous S.
            first= (vals_plus,vec_plus) if branch==1 else (vals_minus,vec_minus)
            second=(vals_minus,vec_minus) if branch==1 else (vals_plus,vec_plus)
            # chronological: plus p*dt/N, then minus (1-p)*dt/N.
            Ccyc=evol(*second,(1-pj)*dt/N)@evol(*first,pj*dt/N)
            out=np.linalg.matrix_power(Ccyc,N)@out
        tgt=Utarget_plus if branch==1 else Utarget_minus
        result.append(norm(out-tgt,2))
    upper=float(sum(pj*(1-pj)*dt**2*C/N for pj in p))
    segments.append(dict(cycles_per_segment=N,total_echo_cycles=64*N, parity_pulses_at_least=128*N,
                       error_plus=result[0],error_minus=result[1],error=max(result),first_order_bound=upper))

# Symmetric Strang echo, with a rigorous nested-commutator error bound
# from the standard 2-term unitary Strang product inequality.
strang_segments=[]
strang_bound_coefficient=0.0
for pj in p:
    Aa=pj*Mplus; Bb=(1-pj)*Mminus
    cc=Aa@Bb-Bb@Aa
    cA=Aa@cc-cc@Aa
    cB=Bb@cc-cc@Bb
    strang_bound_coefficient+= dt**3*(norm(cB,2)/12 +norm(cA,2)/24)
for N in [1,4,16,64,256,1024,4096,65536,116590,1048576]:
    errors=[]
    for branch in (+1,-1):
        out=np.eye(3,dtype=complex)
        for pj in p:
            first=(vals_plus,vec_plus) if branch==1 else (vals_minus,vec_minus)
            second=(vals_minus,vec_minus) if branch==1 else (vals_plus,vec_plus)
            eA=evol(*first, pj*dt/(2*N))
            cyc=eA@evol(*second,(1-pj)*dt/N)@eA
            out=np.linalg.matrix_power(cyc,N)@out
        errors.append(norm(out-(Utarget_plus if branch==1 else Utarget_minus),2))
    strang_segments.append(dict(cycles_per_segment=N,error=max(errors),rigorous_error_bound=strang_bound_coefficient/N**2))

assert strang_bound_coefficient/(116590**2) < 0.000150975
# Compute exact angular rotations in the transverse Bessel doublet.
# For each n, geometric pi rotation is (-1)^(n+1) sigma_y in c,s pair.
sy=np.array([[0.,-1j],[1j,0.]])
for n in [-1,0,1]:
    Rpi=(-1)**(n+1)*sy
    assert np.allclose(Rpi@Rpi,np.eye(2))
    assert abs(Rpi[0,0])<1e-14

eta_ref=0.000682358824
eta_total=0.01/12
margin=eta_total-eta_ref
bound_coef=float(np.sum(p*(1-p))*dt**2*C)
min_cycles_each=math.ceil(bound_coef/margin)
min_total_cycles=64*min_cycles_each
strang_cycles_per_segment=math.ceil(math.sqrt(strang_bound_coefficient/margin))
omega_control=4*omega*np.linalg.norm(V,2)
min_S_seconds=math.sqrt(2)/omega_control
V_RF=0.000412142
f1_R=(R**3-3*s*s*R)/(6*s)
PhiRF_center=V_RF*f1_R/(r0*r0)
RF_symmetry_defect_lower_eV=2*PhiRF_center
payload={
'input':{'a_m':a,'R_m':R,'s_m':s,'r0_m':r0,'c1_box_N320_abs_grid_estimate':c1,'num_segments':64,
         'RF_voltage_V':V_RF,'control_max_u':4},
'constants':{'omega_rad_s':omega,'k_Coulomb_rad_s':k,'kappa_ratio':kappa,'commutator_norm_s_minus_2':C,
             'T_s':T,'dt_segment_s':dt,'p_min':float(p.min()),'p_max':float(p.max())},
'echo':{'max_gate_error_budget':eta_total,'existing_R43_smoothing_bound':eta_ref,'remaining_echo_margin':margin,
        'rigorous_bound_coefficient_per_segment_repeat_count':bound_coef,
        'cycles_each_segment_sufficient':min_cycles_each,
        'total_cycles_sufficient':min_total_cycles,
        'ideal_parity_pulses_sufficient':2*min_total_cycles,
        'single_cycle_duration_at_sufficiency_s':dt/min_cycles_each,
        'bounded_reference_S_min_duration_s':min_S_seconds,
        'maximum_nonoverlap_S_pulses_within_target_duration':math.floor(T/min_S_seconds),
        'numerical_echo':segments,
        'symmetric_Strang':{'bound_coefficient_per_segment_repeat_count_squared':strang_bound_coefficient,
             'cycles_per_segment_sufficient':strang_cycles_per_segment,
             'total_cycles_sufficient':64*strang_cycles_per_segment,
             'parity_pulses_sufficient':128*strang_cycles_per_segment,
             'cycle_duration_s':dt/strang_cycles_per_segment,
             'numerical_echo':strang_segments}},
'RF':{'f1_at_center_over_a2':f1_R/(a*a),'phi_RF_at_electron_center_V':PhiRF_center,
      'RF_parity_defect_electron_energy_lower_eV':RF_symmetry_defect_lower_eV},
'validity':'Echo assumes instantaneous perfect pi-rotation and a symmetric finite three-mode Hamiltonian with frozen proton branches. RF defect arises from globally unshielded harmonic multipole and is not a full finite-electrode Maxwell model. Numeric errors are Galerkin diagnostics.'
}
(ROOT/'verification_06.json').write_text(json.dumps(payload,indent=2,ensure_ascii=False))
print('omega',omega,'k',k,'ratio',kappa, 'T',T)
print('margin',margin,'N_perseg sufficient',min_cycles_each,'total',min_total_cycles,'kick time',min_S_seconds)
print('Strang sufficient cycles/segment',strang_cycles_per_segment, 'bound coefficient',strang_bound_coefficient)
print('RF phi at torus core',PhiRF_center,'V, symmetry energy >= ', RF_symmetry_defect_lower_eV,'eV')
print('  N cycles/segment ; error ; commutator upper bound')
for r in segments: print(r['cycles_per_segment'],r['error'],r['first_order_bound'])

print('  Strang N cycles/segment ; error ; nested-commutator bound')
for r in strang_segments: print(r['cycles_per_segment'],r['error'],r['rigorous_error_bound'])
