"""Parameterized 312-channel ideal voltage-driver and thermal-crosstalk screening model.
No transistor-level, thermal-FEM or process-calibrated model is implied.
"""
import numpy as np, json,csv
from pathlib import Path
from scipy.spatial.distance import cdist
p=Path(__file__).parent;d=json.loads((p/'design_R8.json').read_text());h=d['heater'];rows=list(csv.DictReader((p/'heater_pinmap_R8.csv').open()));n=len(rows);assert n==312
xy=np.array([[float(r['x_um']),float(r['y_um'])] for r in rows]);D=cdist(xy,xy);np.fill_diagonal(D,np.inf)
# Illustrative thermal sensitivity with symmetric off-diagonal weights and row-sum <= 0.2.
W=np.exp(-D/20);W[~np.isfinite(D)]=0;W*=.2/np.max(W.sum(axis=1));M=np.eye(n)+W
assert np.max(np.sum(abs(M-np.eye(n)),axis=1))<=.20000000001
vmax=h['supply_v'];rh=h['resistance_ohm'];rs=h['series_ohm'];pmax=vmax**2*rh/(rh+rs)**2;p_pi=h['phase_pi_power_w'];tau=h['thermal_resistance_k_w']*h['thermal_capacitance_j_k'];levels=2**h['dac_bits']-1
p0=np.full(n,.5*p_pi/np.pi);rng=np.random.default_rng(20261203);error=np.clip(rng.normal(0,.03,n),-.2,.2)
# Bias geometry at zero error, correct phase error around that operating point.
pt=p0-np.linalg.solve(M,error*p_pi/np.pi);assert np.all((pt>=0)&(pt<=pmax))
voltage=(rh+rs)*np.sqrt(pt/rh);code=np.rint(voltage/vmax*levels).astype(int);v=code/levels*vmax;power=v*v*rh/(rh+rs)**2
phase_error=error+(np.pi/p_pi)*(M@(power-p0));supply=v*v/(rh+rs)
# All 312 channels' step response; identical local RC time constant, not full distributed thermals.
times=np.linspace(0,10*tau,101);rise=(1-np.exp(-times/tau))[:,None];transient=h['thermal_resistance_k_w']*rise*(M@power)[None,:]
phase_lsb_bound=1.2*np.pi/p_pi*(2*vmax**2*rh/(rh+rs)**2/levels);max_abs_delta_power=p_pi/np.pi*.2/.8;uniform_range=[float(p0[0]-max_abs_delta_power),float(p0[0]+max_abs_delta_power)]
assert uniform_range[0]>0 and uniform_range[1]<pmax
assert np.max(abs(phase_error))<=phase_lsb_bound
assert np.all(np.diff(transient,axis=0)>=-1e-12)
# Electrical circuit bank: physical design intent only, ideal DAC and driver model. Every logical output mapped.
with (p/'heater_bank_R8.cir').open('w') as f:
 f.write('R8 ideal DAC voltage buffers and local heater RC - schematic netlist only\n')
 f.write('.subckt HEATER IN TEMP\nRS IN H 5\nRH H 0 500\nBHEAT 0 TEMP I=V(H)*V(H)/500\nRTH TEMP 0 5000\nCTH TEMP 0 2n\n.ends HEATER\n')
 for i,r in enumerate(rows):
  f.write(f'* {i:03d} {r["name"]} DAC code {code[i]}\nV{i} D{i} 0 PULSE(0 {v[i]:.12g} 1u 10n 10n 100u 200u)\nX{i} D{i} T{i} HEATER\n')
 f.write('.tran 0.05u 90u\n.end\n')
with (p/'control_settings_R8.csv').open('w') as f:
 writer=csv.writer(f);writer.writerow(['channel','target','dac_code','voltage_V','heater_power_W','source_power_W','initial_phase_error_rad','residual_phase_error_rad','steady_temperature_rise_K_model'])
 for i,r in enumerate(rows):writer.writerow([i,r['name'],code[i],v[i],power[i],supply[i],error[i],phase_error[i],transient[-1,i]])
summary=dict(scope='illustrative 312-channel ideal DAC and linear thermal response; no transistor or calibrated thermal geometry model',channels=n,crosstalk_max_row_sum=float(np.max(W.sum(axis=1))),assumed_phase_error_sigma_rad=.03,assumed_bounded_trim_rad=.2,uniform_guaranteed_power_range_w=uniform_range,trim_operating_supply_power_w=float(supply.sum()),max_supply_power_w=n*vmax*vmax/(rh+rs),max_residual_phase_rad=float(np.max(abs(phase_error))),rms_residual_phase_rad=float(np.sqrt(np.mean(phase_error**2))),worst_grid_lsb_bound_rad=float(phase_lsb_bound),thermal_time_constant_us=tau*1e6,model_max_temperature_rise_k=float(transient[-1].max()),model_mean_temperature_rise_k=float(transient[-1].mean()),supply_current_a=float(supply.sum()/vmax),uncalibrated_crosstalk=True)
(p/'control_R8.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
