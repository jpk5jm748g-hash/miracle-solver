#!/usr/bin/env python3
"""Check stored V4 evidence consistency; not an independent physical validation."""
import json,math
from fractions import Fraction as F
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data';read=lambda n:json.loads((D/n).read_text())
a=read('v4_spectral.json');assert a['certified_H2_lower_Eh']=='-2.004' and a['certified_H2_upper_Eh']=='-1.17355'
b=read('v4_hydrogen_tdse.json');assert len(b)==5 and b[0]['field_au']==0 and abs(b[0]['nonnegative_box_population'])<1e-10;assert max(z['norm_error'] for z in b)<1e-9;assert all(abs(z['negative_energy_population']+z['nonnegative_box_population']-1)<1e-9 for z in b)
c=read('v4_h3_geometry.json');assert all(min(z['hessian_eigenvalues_Eh_per_bohr2'])>0 for z in c['refinement']);assert abs(c['equal_side_bohr']-1.648694252)<1e-6
d=read('v4_shape_control.json');assert all(z['max_componentwise_force_error_Eh_per_bohr']>0 for z in d['protocols'])
e=read('v4_device_certificate.json');
for x in e['floquet']:
 lo,hi=map(F,x['trace_enclosure'].strip('[]').split(', '));assert -2<lo<=hi<2
p=F(247731,250000);s=F(999,1000);f=F(1,1000)
for x in e['synthetic_instrument_budgets']:
 M,m,K=x['M'],x['m'],x['K'];g=p*s**m;delta=F(x['max_half_diamond_exact']);assert M*((1-p)*f**m/g+(1-g)**K+K*m*delta)==F(1,10**6)
out={'stored_evidence_consistency':'PASS','interval_floquet_trace_range':'PASS','exact_rational_policy_budgets':'PASS','physical_continuum_and_device_certification':'NOT CLOSED'};(D/'v4_checks.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
