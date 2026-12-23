#!/usr/bin/env python3
"""Independent analytic and numerical checks for the R09 exact-transfer statements."""
import sys, math, numpy as np
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
from r09_darkstate import theta,dtheta_ds,hamiltonian,integrate,compute,T,threedft

count=0

def check(cond, desc):
    global count
    assert cond, f'FAILED {desc}'
    count+=1

for s in np.linspace(0,1,61):
    a=theta(s);d=np.array([np.cos(a),0,-np.sin(a)],complex)
    dd=dtheta_ds(s)*np.array([-np.sin(a),0,-np.cos(a)],complex)
    h=hamiltonian(s)
    check(np.linalg.norm(h@d-1j*dd)<3e-14,f'exact dark transport s={s}')
    check(abs(d[1])<1e-14,f'no lossy occupancy s={s}')
    check(abs(np.vdot(d,d)-1)<1e-14,f'normalization s={s}')

check(abs(theta(0))<1e-15,'initial angle')
check(abs(theta(1)-np.pi/2)<1e-15,'terminal angle')
check(abs(theta(.5)-np.pi/4)<1e-15,'mobius midpoint')
swap=np.array([[0,0,1],[0,1,0],[1,0,0]],complex)
dmid=np.array([1/np.sqrt(2),0,-1/np.sqrt(2)],complex)
check(np.linalg.norm(swap@dmid+dmid)<1e-15,'mobius swap eigenvalue -1')

all_data,sims=compute(write=True)
ideal=sims['ideal_mobius_cd']
check(abs(ideal['p_C']-1)<2e-10,'exact CD numerical output')
check(ideal['p_B_max']<1e-16,'middle is strictly dark to integrator tolerance')
check(sims['no_counterdiabatic']['p_C']<0.95,'CD necessary for these pulses')
check(sims['no_counterdiabatic_with_swap']['p_C']<0.95,'CD necessary with fixed swap')
check(abs(sims['intermediate_1GHz_detuning']['p_C']-1)<2e-10,'arbitrary intermediate detuning case')
check(abs(sims['intermediate_twice_loss']['p_C']-1)<2e-10,'arbitrary intermediate rate case')
check(abs(sims['equal_rail_loss_1e4_s']['p_C']-np.exp(-1e4*T))<2e-10,'exact endpoint-loss identity')
check(sims['cd_phase_error_1mrad']['p_C']<1,'CD phase error breaks exactness')
check(sims['cd_amplitude_error_0p1pct']['p_C']<1,'CD amplitude error breaks exactness')
check(sims['two_photon_detuning_1MHz']['p_C']<1,'two photon detuning breaks exactness')
check(threedft()['common_mode_leakage']<1e-30,'T3 root-of-unity exact null')
check(abs(threedft()['signal_unit_norm']-1)<1e-15,'T3 selected signal norm one')

# Robustness to intermediate detuning and decay: input/output remain lossless despite
# physical occupation of the middle mode being zero in the ideal controlled limit.
for kappa_over_2pi_MHz in [0,50,100,200,400]:
    for detuning_over_2pi_MHz in [-500,0,500]:
        rr=integrate(middle_loss=kappa_over_2pi_MHz*2*np.pi*1e6,
                     middle_detuning=detuning_over_2pi_MHz*2*np.pi*1e6,sample=41)
        check(abs(rr['p_C']-1)<2e-9,f'sweep kappa={kappa_over_2pi_MHz},delta={detuning_over_2pi_MHz}')

# Same H and controls, endpoint loss makes p_C=e^{-gamma T} and not 1.
for gamma in [0,1e3,1e4,1e5]:
    rr=integrate(rail_loss=gamma,sample=41)
    check(abs(rr['p_C']-np.exp(-gamma*T))<2e-9,f'endpoint gamma={gamma}')

# Gaussian envelope shape changes are allowed by exact CD identity.
for sigma_factor in [.5,1.,1.8]:
    rr=integrate(sig=sigma_factor*13.331378951e-9,sample=41)
    check(abs(rr['p_C']-1)<2e-9,'Gaussian sigma variation')

print(f'R09 PASS: {count} explicitly executed checks; all exact-model conclusions validated.')
