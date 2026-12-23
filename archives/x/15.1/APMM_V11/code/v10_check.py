"""Checks executed on archived V10 outputs. PASS does not mean experimental validation."""
from pathlib import Path
import json, math, hashlib, numpy as np
P=Path(__file__).resolve().parents[1];d=P/'data'
j=json.loads((d/'v10_system.json').read_text()); i=json.loads((d/'v10_interfaces.json').read_text()); t=json.loads((d/'v10_thermal_cavity.json').read_text()); rows=json.loads((d/'v10_field.json').read_text())
for x in rows:
    assert x['rf_update']<1e-9 and x['dc_update']<1e-9
    assert abs(x['dc_axial_curvature_per_mm2']+2*x['dc_radial_curvature_per_mm2'])<1e-7
for x in j['trap'].values():
    assert abs(x['det']-1)<1e-10 and -2<x['sampled_trace_min']<=x['sampled_trace_max']<2
for x in j['trajectories']:assert x['inside_count']==x['trials']==64
for x in j['rate_cases']:assert x['norm_error']<1e-12 and min(x['prob'])>=-1e-12
assert i['axial_release']['reached_3p75mm'] and i['fast_bias']['gate_step_1pct_settle_s']<2e-7
assert 8*i['fast_bias']['bias_branch_RF_loss_W']<j['rf']['loss_W']
assert t['thermal']['heat_load_W']<t['thermal']['allocated_capacity_W']
assert abs(t['wall_power_W']/j['rate_optimal_target_s']-t['energy_J_per_target_arrival'])<1e-12
# Inherited files: prior authority PDF intentionally replaced, exact source and ledgers archived.
redirect={'APMM_V9.tex':'data/v9_authority.tex','README.md':'data/v9_readme.md','STATUS.md':'data/v9_status.md'}
count=0
for row in (d/'v9_SHA256SUMS').read_text().splitlines():
    digest,name=row.split(maxsplit=1);name=name.lstrip('*').removeprefix('./')
    if name=='APMM_V9.pdf':continue
    f=P/redirect.get(name,name)
    assert hashlib.sha256(f.read_bytes()).hexdigest()==digest, str(f)
    count+=1
print(f'PASS: {count} inherited entries retained byte-identical (V9 PDF replaced by cumulative V10 PDF).')
print('PASS: discrete field updates, symmetry, sampled Floquet and trajectories, probability normalization, gate response and energy ledger checks.')
print('NOT CLOSED: mesh convergence, collision/injection, actual state-specific rates, delivered product, hardware and efficiency.')
