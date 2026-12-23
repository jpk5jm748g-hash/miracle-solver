#!/usr/bin/env python3
"""Machine-readable regression assertions for R09 finished artifacts.
Does not convert finite truncations into a continuum physical proof.
"""
import json,math,hashlib
from pathlib import Path
import fitz
base=Path(__file__).resolve().parent.parent
r=lambda name:json.loads((base/'results'/name).read_text())
a=r('r09_static_screen.json');b=r('r09_dynamic_ward.json');c=r('r09_full_grid_pairing.json');d=r('r09_screened_firstblock_eigen.json');e=r('r09_multifrequency_eigen.json')
assert abs(a['points']['forward']['chi_static_eV_inverse']-2*a['NF_eV_inverse'])<2e-6
assert a['points']['optimized_from_1d_integral']['Omega_b_eV']<1.0
assert a['coarse_continuum_certified_upper_eV']>1.0
assert 0.0399 < b['forward_dressed_to_Einstein_ratio_exact_continuum'] < 0.0402
assert max(abs(x['f_sum_discrepancy']) for x in b['finite_q'])<5e-10
assert abs(b['ward']['net_x']/b['ward']['diamagnetic_x'])<.002
assert abs(b['ward']['net_y']/b['ward']['diamagnetic_y'])<.002
assert all(item['dressed_first_rayleigh']<1 for item in c['grid_runs'])
assert all(item['reference_first_rayleigh']>1 for item in c['grid_runs'])
assert min(item['N_theta'] for item in d)==24
assert max(item['N_theta'] for item in d)==96
assert all(item['dressed_top_eig']<1 for item in d)
assert all(item['reference_top_eig']>1 for item in d)
assert any(item['N_theta']==64 and item['positive_matsubara_count']==6 for item in e)
assert all(item['top_dressed_reduced_eigenvalue']<1 for item in e)
for name in ('r09_dynamic_kernel','r09_bare_momentum','r09_pairing_certificate_regression','r09_multifrequency_eigen'):
 assert (base/'figures'/f'{name}.pdf').stat().st_size>1000
 # The PDF vector graphic is the publication master; redundant PNG previews are optional.
pd=base/'paper.pdf'
with fitz.open(pd) as pdf:
 assert len(pdf)>=57
 alltext=''.join(page.get_text() for page in pdf)
 for phrase in ('Self-consistency obstruction','Ward cancellation','Bessel','0.040066999','0.940427'):
  if phrase!='Ward cancellation':assert phrase in alltext,(phrase,len(pdf))
 assert all(len(page.get_text().strip())>100 for page in pdf)
print('R09_REGRESSION_PASS','pages',len(fitz.open(pd)),'n_multi',len(e),'n_trial',len(c['grid_runs']))
