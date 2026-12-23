"""Explicit engineering envelope: lumped heat model and circuit static preflight."""
from design_r07 import *
from scipy.constants import physical_constants
from scipy.linalg import eigh
import json,csv,math
r=json.loads((ROOT/'refined_r07.json').read_text());hwd=json.loads((ROOT/'hardware_r07.json').read_text());p=r['power_budget'];f=r['calibration']['flux_Phi0'];Phi0=physical_constants['mag. flux quantum'][0]
# Small-signal 2-node LC circuit, not a distributed EM solution.
Cm=np.array([[Ctot,-Cc],[-Cc,Ctot]])*1e-15
L_b=(Phi0/(2*np.pi))**2/(h*EJb*1e9);L_s=(Phi0/(2*np.pi))**2/(h*EJs*1e9)
linear=[]
for fl in (0,phi,f):
    ls=L_s/np.cos(np.pi*fl);w=eigh(np.diag([1/ls,1/L_b]),Cm,eigvals_only=True);linear.append({'flux_Phi0':fl,'plasma_modes_GHz':(np.sqrt(w)/(2*np.pi*1e9)).tolist()})
# Explicit assumed dissipative matched lines. Entire energy deposited at stage is a conservative scenario for heat calculation, not actual cable routing.
Eshot=p['matched_flux_line_energy_J']+p['matched_drive_line_energy_J']+p['matched_extraction_line_energy_J']
Gth=1e-5;Cth=1e-8;theta0=.05;tau=Cth/Gth
rows=[]
for rate in [100,1000,10000,100000,1000000]:
    dt=1/rate;decay=math.exp(-dt/tau);rise=Eshot/Cth;peak=rise/(-math.expm1(-dt/tau));trough=peak*decay
    # recursion independently checks analytic fixed point for 20 thermal time constants
    n=math.ceil(20*tau/dt);x=rise*(1-decay**n)/(1-decay) if decay!=1 else n*rise
    rows.append({'shots_per_second':rate,'heat_W':Eshot*rate,'mean_temperature_K':theta0+Eshot*rate/Gth,'peak_temperature_K':theta0+peak,'trough_temperature_K':theta0+trough,'peak_after_20_tau_K':theta0+x,'small_signal_valid_assumed':peak<.005})
# Exact thermal reset channel example: gamma=1/T1, not measured T1 reset for the true coupled device.
reset=[]
for t in [0,100,500,921.0340371976183,1000]:reset.append({'time_us':t,'trace_distance_upper':math.exp(-t/100)})
read=[]
for fl in (0,f):
    fs=levels(EJs*np.cos(np.pi*fl))[0][1]
    for label,fq,fr in [('S',fs,6.5),('B',5.,6.8)]:
        delta=fq-fr;purcell=2*np.pi*.002*1e9*(.03/delta)**2;Tpur=1e6/purcell;Ttotal=1/(1/200+1/(10*Tpur));read.append({'flux_Phi0':fl,'channel':label,'Tpurcell_unfiltered_us':Tpur,'T1_total_us_if_internal_200us_and_filter_10x':Ttotal})
result={'capacitance_matrix_fF':(Cm*1e15).tolist(),'capacitance_positive_eigs_fF':(np.linalg.eigvalsh(Cm)*1e15).tolist(),'LJ_source_idle_nH':L_s*1e9,'LJ_battery_nH':L_b*1e9,'linearized_LC':linear,'thermal_assumptions':{'G_W_K':Gth,'C_J_K':Cth,'T0_K':theta0,'tau_s':tau,'shot_J':Eshot,'heat_location':'entire matched line energy at cold stage, illustrative; no fridge spec'},'thermal_sweep':rows,'reset_channel_example':reset,'readout_filter_scenarios':read}
(ROOT/'thermal_r07.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
