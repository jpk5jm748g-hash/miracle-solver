"""Verify reproducible numerical diagnostics (not interval-arithmetic certificates)."""
from pathlib import Path
import json, math
r=json.loads(Path(__file__).with_name('results.json').read_text())
for row in r['sauter']:
    assert row['max_abs_error'] < 1e-10
    assert row['bloch_residual'] < 1e-9
    assert 0 <= row['min_f'] <= row['max_f'] <= 1
h=r['homogeneous_3d']; base=h[:3]
assert all(b['max_abs_energy_density_drift'] > a['max_abs_energy_density_drift'] for b,a in zip(base,base[1:]))
assert base[-1]['max_abs_energy_density_drift'] < 1e-9
assert base[-1]['max_bloch_residual'] < 1e-6
for row in r['inhomogeneous_ring']:
    assert row['local_continuity_residual'] < 1e-12
    assert row['gauge_covariance_residual'] < 1e-12
    assert row['projector_residual'] < 1e-10
    assert abs(row['matter_energy_gain']-row['integrated_work']) < 1e-6
s=r['inhomogeneous_3d_backreaction']
for row in s:
    assert row['max_gauss_residual'] < 1e-12
    assert row['max_continuity_residual'] < 1e-12
    assert row['final_magnetic_energy_density'] > 0
assert s[-1]['max_energy_density_drift'] < 1e-8
assert s[-1]['max_projector_residual'] < 1e-7
assert all(b['max_energy_density_drift'] > a['max_energy_density_drift'] for b,a in zip(s,s[1:]))
assert 1.32e18 < r['SI']['E_critical_V_per_m'] < 1.33e18
assert 2.4e-23 < r['SI']['delta_n_at_2p5_T'] < 2.6e-23
print('PASS: Sauter spectrum, projector/Bloch invariants, link covariance, local continuity, Gauss propagation, time-step energy diagnostics, and SI scales.')
print('Scope: sampled floating-point verification; not a full continuum or apparatus-efficiency certificate.')
