#!/usr/bin/env python3
"""R09: reproducible three-mode loss-avoiding counterdiabatic transfer.
Dimensionless integration s=t/T, exact Lindblad no-jump evolution with vacuum jumps.
Only idealized central-resonator decay; endpoint and control errors are explicitly parameterized.
"""
import json, csv, math, argparse
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import norm

T = 40e-9
SIGMA = 13.331378951e-9    # inherited R08 numerical pulse width, not reoptimized here
G0 = 2*np.pi*100e6
KAPPA_B = 2*np.pi*200e6
OUT = Path(__file__).resolve().parents[1] / 'data'


def theta(s): return np.pi/4 * (1-np.cos(np.pi*s))
def dtheta_ds(s): return (np.pi**2/4)*np.sin(np.pi*s)
def gauss_coupling(s, peak_g=G0, width=SIGMA):
    return peak_g*T*np.exp(-0.5*((s-0.5)*T/width)**2)


def hamiltonian(s, *, cd=True, cd_gain=1., cd_phase=0., middle_detuning=0., rail_detuning=0., gpeak=G0, sig=SIGMA):
    """Dimensionless H*T/hbar in rotating frame, with A/B/C mode order."""
    angle = theta(s)
    om = gauss_coupling(s, gpeak, sig)
    ab, bc = om*np.sin(angle), om*np.cos(angle)
    ac = 1j * (dtheta_ds(s) if cd else 0.) * cd_gain * np.exp(1j*cd_phase)
    return np.array([[0, ab, ac],
                     [ab, middle_detuning*T, bc],
                     [np.conj(ac), bc, rail_detuning*T]],dtype=complex)


def integrate(cd=True, *, mobius=True, middle_loss=KAPPA_B, rail_loss=0., cd_gain=1., cd_phase=0., middle_detuning=0., rail_detuning=0., gpeak=G0, sig=SIGMA, rtol=2e-11, atol=2e-13, sample=801):
    """Single-excitation Lindblad state: one jump goes to vacuum (no re-excitation).
    Returns unconditional probabilities, not postselected probabilities.
    """
    rates = T * np.array([rail_loss, middle_loss, rail_loss],dtype=float)
    def f(s, psi):
        h=hamiltonian(s,cd=cd,cd_gain=cd_gain,cd_phase=cd_phase,middle_detuning=middle_detuning,rail_detuning=rail_detuning,gpeak=gpeak,sig=sig)
        return -1j*(h@psi)-0.5*rates*psi
    y0=np.array([1.+0j,0j,0j])
    s1=solve_ivp(f,(0,0.5),y0,rtol=rtol,atol=atol,method='DOP853',dense_output=True)
    if not s1.success: raise RuntimeError(s1.message)
    ymid=s1.y[:,-1]
    if mobius: ymid = ymid[[2,1,0]]  # S|D(T/2)>=-|D(T/2)>
    s2=solve_ivp(f,(0.5,1.),ymid,rtol=rtol,atol=atol,method='DOP853',dense_output=True)
    if not s2.success: raise RuntimeError(s2.message)
    y=s2.y[:,-1]
    ts=np.linspace(0.,1.,sample)
    amps=np.array([(s1.sol(s) if s <= 0.5 else s2.sol(s)) for s in ts]);pop=np.abs(amps)**2
    vacuum=max(0.,1.-np.vdot(y,y).real)
    return dict(p_C=float(abs(y[2])**2),p_A=float(abs(y[0])**2),p_B_final=float(abs(y[1])**2),
      p_B_max=float(np.max(pop[:,1])),vacuum_probability=float(vacuum),
      norm_error=float(abs(1-np.vdot(y,y).real)),
      t_ns=(ts*T*1e9).tolist(),p_A_t=pop[:,0].tolist(),p_B_t=pop[:,1].tolist(),p_C_t=pop[:,2].tolist(),
      p_lost_t=(np.maximum(0,1-np.sum(pop,axis=1))).tolist(),amplitude_C=[float(y[2].real),float(y[2].imag)])


def threedft():
    o=np.exp(2j*np.pi/3)
    u=np.ones(3,dtype=complex)/np.sqrt(3)
    v=np.array([1,o,o*o],complex)/np.sqrt(3)
    return dict(common_mode_leakage=float(abs(np.vdot(u,v))**2),signal_unit_norm=float(abs(np.vdot(v,v))**2),phase_degrees=[0,120,240])


def compute(write=True):
    cases={
      'ideal_mobius_cd': {},
      'ideal_without_midpoint_swap': {'mobius':False},
      'no_counterdiabatic': {'cd':False,'mobius':False},
      'no_counterdiabatic_with_swap': {'cd':False,'mobius':True},
      'intermediate_1GHz_detuning': {'middle_detuning':2*np.pi*1e9},
      'intermediate_twice_loss': {'middle_loss':2*KAPPA_B},
      'equal_rail_loss_1e4_s': {'rail_loss':1e4},
      'cd_phase_error_1mrad': {'cd_phase':0.001},
      'cd_amplitude_error_0p1pct': {'cd_gain':1.001},
      'two_photon_detuning_1MHz': {'rail_detuning':2*np.pi*1e6},
    }
    simulations={k:integrate(**v) for k,v in cases.items()}
    compact={k:{j:x for j,x in result.items() if j not in ('t_ns','p_A_t','p_B_t','p_C_t','p_lost_t')} for k,result in simulations.items()}
    cfg=dict(duration_ns=T*1e9, gaussian_sigma_ns=SIGMA*1e9,
             gpeak_over_2pi_MHz=G0/(2*np.pi*1e6),middle_decay_over_2pi_MHz=KAPPA_B/(2*np.pi*1e6),
             counterdiabatic_peak_over_2pi_MHz=np.pi**2/(4*T*2*np.pi*1e6),
             endpoint_rail_loss_per_second=0.,origin='synthetic exact-control three-mode model, not measured')
    data={'configuration':cfg, 'fourier_null':threedft(),'cases':compact,'rail_loss_exact_analytic':float(np.exp(-1e4*T))}
    if write:
        OUT.mkdir(parents=True,exist_ok=True)
        (OUT/'r09_exact_transfer.json').write_text(json.dumps(data,indent=2))
        with (OUT/'r09_control_trajectories.csv').open('w',newline='') as f:
            w=csv.writer(f);w.writerow(['time_ns','ideal_A','ideal_B','ideal_C','ideal_loss','noCD_A','noCD_B','noCD_C','noCD_loss'])
            ideal=simulations['ideal_mobius_cd']; other=simulations['no_counterdiabatic']
            for vals in zip(ideal['t_ns'],ideal['p_A_t'],ideal['p_B_t'],ideal['p_C_t'],ideal['p_lost_t'],other['p_A_t'],other['p_B_t'],other['p_C_t'],other['p_lost_t']): w.writerow(vals)
    return data,simulations


if __name__=='__main__':
 data,_=compute()
 print(json.dumps(data,indent=2))
