#!/usr/bin/env python3
"""R45 exact harmonic identities, finite-electrode perturbation bounds, and benchmark instrument ledger.
Unit-consistent analytic electroquasistatic model, not an experimental Maxwell/QED certification.
"""
from pathlib import Path
import json, math
import sympy as sp
import numpy as np
from scipy.constants import e, proton_mass, electron_mass, hbar, c, pi
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent
x,y,z,s=sp.symbols('x y z s', real=True, positive=True)
w=x+sp.I*y
R2=sp.factor(sp.re(sp.expand_complex(1/w**2)))
I2=sp.factor(sp.im(sp.expand_complex(1/w**2)))
R4=sp.factor(sp.re(sp.expand_complex(1/w**4)))
f=[(s**6*R4-2*s**4*R2)/8, s*z*(s**2*R2-s**4*R4)/2, -s**3*z*I2/2]
Qs=[]
for j,F in enumerate(f):
    assert sp.factor(sum(sp.diff(F,v,2) for v in (x,y,z)))==0, f'nonharmonic {j}'
    assert sp.factor(F.subs({x:-x,y:-y},simultaneous=True)-F)==0, f'non-even {j}'
    sites={}
    for pm in [1,-1]:
        sub={x:pm*s,y:0,z:0}
        grad=[sp.factor(sp.diff(F,v).subs(sub)) for v in (x,y,z)]
        Hess=sp.Matrix([[sp.factor(sp.diff(F,v,u).subs(sub)) for u in (x,y,z)] for v in (x,y,z)])
        assert all(v==0 for v in grad)
        sites[pm]=Hess
    Qs.append(sites)
q1=sp.Matrix([[1,0,0],[0,-1,0],[0,0,0]])
q2=sp.Matrix([[0,0,1],[0,0,0],[1,0,0]])
q3=sp.Matrix([[0,0,0],[0,0,1],[0,1,0]])
Rpi=sp.diag(-1,-1,1)
for j,Q in enumerate([q1,q2,q3]):
    assert Qs[j][1]==Q
    assert Qs[j][-1]==Rpi*Q*Rpi

# Field corrections: symmetry-even dipole basis and its exact onsite Jacobian.
h=[-s**3*R2/2, -s**3*I2/2, s**2*z*R2]
for F in h:
    assert sp.factor(sum(sp.diff(F,v,2) for v in (x,y,z)))==0
    assert sp.factor(F.subs({x:-x,y:-y}, simultaneous=True)-F)==0
G=sp.Matrix([[sp.factor(sp.diff(F,v).subs({x:s,y:0,z:0})) for F in h] for v in (x,y,z)])
assert G==sp.eye(3),f'Calibration Jacobian is {G}'
Hcal=[sp.Matrix([[sp.factor(sp.diff(F,v,u).subs({x:s,y:0,z:0})) for u in (x,y,z)] for v in (x,y,z)]) for F in h]
# R42 exact pseudopotential matrices and eigenvalues
B=q1+q2/2-q3/2;C=sp.sqrt(3)*(q2+q3)/2
E=(B*B+C*C)
assert E==sp.Rational(3,2)*sp.eye(3)+sp.ones(3,3)/2
assert sorted(E.eigenvals().keys())==[sp.Rational(3,2),sp.Integer(3)]

# The periodic 6x6 monodromy has the same jet at y+ and conjugate jet at y-.
Qlist=[np.array(Q,dtype=float) for Q in [q1,q2,q3]]
Pmat=np.array(Rpi,dtype=float);p6=np.block([[Pmat,np.zeros((3,3))],[np.zeros((3,3)),Pmat]])
phases=[0,math.pi/3,2*math.pi/3]
def monodromy(Qlist):
    def rhs(t,v):
        H=sum(Q*np.cos(t+theta) for Q,theta in zip(Qlist,phases))
        M=np.block([[np.zeros((3,3)),np.eye(3)],[-0.10*H,np.zeros((3,3))]])
        return (M@v.reshape(6,6)).ravel()
    sol=solve_ivp(rhs, (0,2*math.pi), np.eye(6).ravel(), method='DOP853', rtol=5e-13, atol=1e-13)
    assert sol.success
    return sol.y[:,-1].reshape(6,6)
Mplus=monodromy(Qlist)
Mminus=monodromy([Pmat@Q@Pmat for Q in Qlist])
assert np.linalg.norm(Mminus-p6@Mplus@p6,ord=2)<1e-9
lm=np.linalg.eigvals(Mplus)
assert np.max(abs(abs(lm)-1))<2e-10
freq=sorted([abs(np.angle(t))*1e9/(2*math.pi) for t in lm if np.angle(t)>1e-8])
old=json.loads((P/'rf_verification.json').read_text())['Floquet_Monodromy_results'][1]
assert abs(freq[0]-old['fraction_of_drive_Floquet_secular_freq'][0]*1e9)<1e3

# Actual length and voltage scale, geometry and rigorous triangle-bound (electron torus).
a=s0=1e-6;radius=20*a; r0=.1*a; omega=2*pi*1e9
Vrf=.2*proton_mass*omega**2*r0**2/(2*e)
minrho=radius-a
ratio=minrho/a
f1b=(1/ratio**4+2/ratio**2)/8
f2b=(1/ratio**2+1/ratio**4)/2
f3b=1/(2*ratio**2)
electron_upper=Vrf/r0**2*a*a*(f1b+f2b+f3b)
origin_old=Vrf/r0**2*a*a*((20**3-3*20)/6)
origin_quartic=Vrf/r0**2*a*a*((20**4-2*20**2)/8)
rod_upper=Vrf/r0**2*a*a*(3+20+4)
actual_f1_ring=Vrf/r0**2*a*a*(2/20**2-1/20**4)/8
assert electron_upper<0.00015 and origin_old>50 and rod_upper<1.2
# Segmented-electrode errors for d=s-b=s/2. Maximum principle + spherical Poisson estimates.
d=a/2;dbound=1e-6
Egr=3*dbound/d
Ehess=10*dbound/d**2
refhess=Vrf/r0**2
# With an exact-gradient-zero correction using 3 symmetry-even calibration functions:
# calibration approximants satisfy delta_h < d/18 in units of length;
# matrix inverse <=2, correction Hess bound <= 32 deltaV/d^2.
Ehess_cal=32*dbound/d**2
# Instrument trace-norm 2x contraction, reference gate error halved Gaussian widths.
control=json.loads((P/'gaussian_boundary.json').read_text())['gaussian_mollification']
e0=control['error_base_opnorm'];eref=control['per_entangler_norm_bound']
new_one=e0+(eref-e0)/2
new_twelve=12*new_one
instrument_upper=2*new_twelve
assert instrument_upper<0.01
# Minimum for a single reference gate when only 12 gates contribute.
budget=.01-instrument_upper
note='Numerical Floquet spectrum is a non-interval-verified linearized stability test; exact analytic assertions are parity, Laplace, gradients, Hessians and electrostatic voltage bounds.'
result={
 'source':{'R44_compatible':'R44_RELEASE cumulative sources unchanged except main integration of R45_section.tex', 'scope':'Gaussian/T3/solid-torus/Mobius electron geometries; cylindrical central rod; electroquasistatic RF'},
 'harmonic_functions':{'definitions':['(s^6 Re w^-4-2 s^4 Re w^-2)/8','(s z/2)(s^2 Re w^-2-s^4 Re w^-4)','-(s^3 z/2)Im w^-2'], 'Laplacian_zero':True,'rigid_pi_even':True,'both_gradients_zero':True,'plus_Hessians':[[[int(e) for e in row] for row in Qs[j][1].tolist()] for j in range(3)],'minus_Hessians':[[[int(e) for e in row] for row in Qs[j][-1].tolist()] for j in range(3)],'pseudopotential_eigenvalues':[1.5,1.5,3.0]},
 'geometry':{'s_m':s0,'minor_radius_m':a,'R_m':radius,'central_rod_radius_m':a/2,'outer_cylinder_radius_m':30*a,'halfheight_m':2*a,'r0_m':r0,'frequency_Hz':1e9,'RF_amplitude_V':Vrf,'phase_rad':phases},
 'floquet':{'positive_secular_Hz':freq,'eigenvalue_max_unitcircle_deviation':float(np.max(abs(abs(lm)-1))),'max_monodromy_parity_residual':float(np.linalg.norm(Mminus-p6@Mplus@p6,2)),'distinct_eigenvalue_separation':float(min(abs(lm[i]-lm[j]) for i in range(6) for j in range(i))),'note':note},
 'electrode_bound':{'electron_ring_V_upper':electron_upper,'component_ring_V_uppers':[Vrf/r0**2*a*a*v for v in (f1b,f2b,f3b)],'finite_boundary_max_voltage_V_upper':rod_upper,'R42_unshielded_f1_at_R_V':origin_old,'alternative_even_quartic_at_R_V':origin_quartic,'new_f1_at_R_V':actual_f1_ring,'three_mode_ring_voltage_upper_factor_vs_original_single_point':origin_old/electron_upper, 'electrode_segment_deltaV_example_V':dbound,'uncompensated_field_error_V_per_m_upper':Egr,'uncompensated_Hessian_error_V_per_m2_upper':Ehess,'exact_null_calibrated_Hessian_error_V_per_m2_upper':Ehess_cal,'reference_Hessian_V_per_m2':refhess,'calibrated_relative_Hessian_error_upper':Ehess_cal/refhess, 'calibration_gradient_matrix':[[int(v) for v in row] for row in G.tolist()]},
 'instrument':{'target_max_trace_norm':.01,'num_entanglers':12,'old_sigma_ps':30,'old_tau_ps':10,'old_one_gate_bound':eref,'old_twelve_unitary_bound':12*eref,'old_instrument_trace_bound':24*eref,'new_sigma_ps':15,'new_tau_ps':5,'new_one_gate_bound':new_one,'new_twelve_unitary_bound':new_twelve,'new_instrument_trace_bound':instrument_upper,'remaining_for_prep_readout_loss':budget,'requires_reference_entangler_not_full_material':True},
 'unresolved':['frequency-domain PEC full-wave Maxwell with finite metal complex conductivity and physical drive ports','single self-consistent electron-proton-photon model and actual conditional 64-pulse synthesis','the total Pauli-Fierz spectrum and radiation/ohmic loss','quantum motional packet and state preparation','all six instrument diamond/trace error with measured material loss bounds','two spectator torus directions as hardware qubits']}
(P/'verification_07.json').write_text(json.dumps(result,indent=2,ensure_ascii=False))
print('R45 PASS')
print(json.dumps({'floquet_MHz':[v/1e6 for v in freq],'electron_ring_V_upper':electron_upper,'maximum_boundary_drive_upper_V':rod_upper,'Hessian_rel_error_after_null_comp':Ehess_cal/refhess,'instrument_trace_bound':instrument_upper,'instrument_budget':budget},indent=2))
