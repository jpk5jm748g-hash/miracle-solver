"""Checks of stored executed evidence, not a formal interval ODE certificate."""
from pathlib import Path
import json, math
import numpy as np
from design_r07 import *
p=Path(__file__).resolve().parent
s=json.loads((p/'simulation_r07.json').read_text());r=json.loads((p/'refined_r07.json').read_text());c=json.loads((p/'crosscheck_r07.json').read_text());t=json.loads((p/'thermal_r07.json').read_text());b=r['baseline'];bs=[s['baseline'],b,c['lab_3level'],c['lab_4level']]
assert len(s['convergence'])==4 and len(s['sweep'])==11 and len(r['sensitivity'])==6
assert all(len(z['states'])==len(z['stages']) for z in bs)
ledger=max(abs(st['ledger_residual_GHz']) for z in bs for st in z['stages']);trace=max(st['trace_error'] for z in bs for st in z['stages']);mineig=min(st['min_eig'] for z in bs for st in z['stages']);cycle=max(abs(z['cycle_ledger_GHz']) for z in bs)
assert ledger<2e-8 and trace<2e-9 and mineig>-2e-8 and cycle<2e-8
assert all(z['cycle_W_on_GHz']>0 for z in bs)
assert max(map(abs,r['calibration']['residual']))<1e-10
assert abs(b['eta_transfer']-r['sensitivity'][0]['eta_transfer'])<1e-6
assert abs(b['eta_transfer']-r['sensitivity'][1]['eta_transfer'])<1e-6
assert abs(b['eta_transfer']-c['lab_4level']['eta_transfer'])<1e-5
assert all(z['commutator_max']==0 for z in c['swap_integer_checks'])
assert np.min(t['capacitance_positive_eigs_fF'])>0
# Check interpolation beyond original grid against direct charge-basis calculation.
fl=r['calibration']['flux_Phi0']; direct,nmat,_=levels(EJs*np.cos(np.pi*fl));interp=max(abs(direct-ES(fl))); nerr=max(abs(np.diag(nmat,1)-NS(fl)))
assert interp<1e-7 and nerr<1e-6
for z in t['thermal_sweep']:assert abs(z['peak_temperature_K']-z['peak_after_20_tau_K'])<1e-9
assert c['direct_charge']['matched_line_storage_ratio']>r['power_budget']['matched_line_storage_ratio_upper_ignoring_fridge_readout']
assert 0<r['power_budget']['combined_storage_plus_signed_flux_recovery_ratio']<1
out={'input_sweep_count':len(s['sweep']),'refined_sensitivity_count':len(r['sensitivity']),'full_cycle_cases':len(bs),'max_stage_energy_residual_GHz':ledger,'max_cycle_energy_residual_GHz':cycle,'max_trace_error':trace,'min_density_eigenvalue':mineig,'flux_interp_energy_error_GHz':float(interp),'flux_interp_charge_error':float(nerr),'rwa_5_vs_4level_eta_abs_diff':abs(r['sensitivity'][0]['eta_transfer']-b['eta_transfer']),'rwa_tight_eta_abs_diff':abs(r['sensitivity'][1]['eta_transfer']-b['eta_transfer']),'lab4_vs_rwa4_eta_abs_diff':abs(c['lab_4level']['eta_transfer']-b['eta_transfer']),'static_splitting_model_max_delta_MHz':max(abs(v) for z in r['static_counterrotating_crosscheck'] for v in z['difference_MHz']),'integer_swap_checks':len(c['swap_integer_checks']),'status':'PASS numerical acceptance of specified reduced models; not fabrication, interval proof, or independent replication'}
(p/'validation_r07.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
