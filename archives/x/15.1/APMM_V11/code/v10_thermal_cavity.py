"""Explicit hardware budgets and harmonic optical cavity estimate, not a synthesis coupling."""
import json, math
from pathlib import Path
from scipy.constants import e,c,epsilon_0,hbar,k,pi
P=Path(__file__).resolve().parents[1];j=json.loads((P/'data/v10_system.json').read_text());i=json.loads((P/'data/v10_interfaces.json').read_text())
nu=2774.506776878597*100*c;w=2*pi*nu;A=172.57204939230917
mu=math.sqrt(A*3*pi*epsilon_0*hbar*c**3/w**3)
L=.001;waist=50e-6;Vm=pi*waist**2*L/4;g=mu*math.sqrt(hbar*w/(2*epsilon_0*Vm))/hbar
cavity=dict(harmonic_transition_wavenumber_cm=nu/(100*c),A_per_s=A,estimated_dipole_Cm=mu,mode_volume_m3=Vm,length_m=L,waist_m=waist,g_rad_s=g,g_over_2pi_Hz=g/(2*pi),kappa_opt_rad_s=2*g,required_optical_Q=w/(2*g),note='Aligned isolated harmonic shear transition only; no H+ + H2 capture transition or actual rotational line strength inferred.')
heat=j['cold_heat_W']; G=100*40e-6/.02; dT=heat/G; Rcontact=(.5/heat)-1/G
P_rf=j['rf']['loss_W'];eta_driver=.5; Ptotal=j['warm_power_W']-P_rf+P_rf/eta_driver
arrivals=j['rate_optimal_target_s']; t=j['rate_optimal_time_s']; p=max(x['prob'][2] for x in j['rate_cases'] if abs(x['t_s']-t)<1e-12)
scaling=[]
for n in [1,16,64,1024]:
    power=50+n*(P_rf/eta_driver+heat/j['COP_assumed']);scaling.append(dict(cells=n,projected_arrivals_s=n*arrivals,wall_power_W=power,energy_J_per_arrival=power/(n*arrivals)))
out=dict(cavity=cavity,thermal=dict(strap_A_m2=40e-6,length_m=.02,conductivity_lower_assumed_W_mK=100,conductance_W_K=G,strap_rise_K=dT,coldhead_K=14.5,target_max_K=15,allowed_total_contact_R_K_W=Rcontact,heat_load_W=heat,allocated_capacity_W=.10),RF_driver_efficiency_assumed=eta_driver,wall_power_W=Ptotal,energy_J_per_target_arrival=Ptotal/arrivals,nominal_target_probability_at_throughput_optimum=p,scaling=scaling,ionization_minimum_eV=15.4259,reaction_heat_eV=1.70,material_ledger='2 H2 + ionization work -> H3+ + H + electron. Charge and nuclei conserved; product remains a stored ion, no neutral bulk product.')
(P/'data/v10_thermal_cavity.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
