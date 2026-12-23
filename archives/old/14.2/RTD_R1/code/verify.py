import json,numpy as np
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
r=json.load(open(D/'oscillator.json')); sp=np.loadtxt(D/'iv_sp.csv',delimiter=',',skiprows=1); tr=np.loadtxt(D/'transmission.csv',delimiter=',',skiprows=1); e=np.loadtxt(D/'em_convergence.csv',delimiter=',',skiprows=1); h=json.load(open(D/'harmonics.json'));ref=np.loadtxt(D/'sp_refinement.csv',delimiter=',',skiprows=1)
checks={
 'transmission_in_unit_interval':bool(tr[:,1:].min()>=0 and tr[:,1:].max()<=1+1e-9),
 'equilibrium_current_zero':bool(abs(sp[0,1])<1e-15),
 'positive_dc_current':bool(sp[:,1].min()>=-1e-15),
 'poisson_fixed_point_residual_below_20nV':bool(sp[:,2].max()<2e-8),
 'fine_grid_negative_current_secant':bool(ref[np.argmin(abs(ref[:,0]-.25)),2]<ref[np.argmin(abs(ref[:,0]-.2)),2]),
 'port_energy_ledger_residual_below_1nW':bool(abs(r['ledger_residual_mW'])*1e-3<1e-9),
 'efficiency_identity':bool(abs(r['efficiency']-r['port_mW']/r['dc_mW'])<1e-12),
 'steady_trace_within_IV_range':bool(r['umin_V']>=sp[:,0].min() and r['umax_V']<=sp[:,0].max()),
 'em_ring_error_decreases':bool(np.all(np.diff(e[:,3])<0)),
 'em_port_relative_flux_defect_below_1e-5':bool(e[-1,-1]/e[-1,-2]<1e-5),
 'harmonics_port_sum_consistent':bool(abs(sum(h['harmonic_port_power_uW'])-1000*r['port_mW'])/(1000*r['port_mW'])<1e-5),
}
for a,b in checks.items(): print(f'{"PASS" if b else "FAIL"}: {a}')
assert all(checks.values());json.dump(checks,open(D/'verification.json','w'),indent=2)
