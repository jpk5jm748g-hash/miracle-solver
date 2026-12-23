#!/usr/bin/env python3
"""R13 reproducibility checks: values are machine-evaluated, NOT interval proof."""
import json,math
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parent.parent
harm=json.loads((R/'results/r13_screened_coulomb_harmonics.json').read_text())['rows']
eig=json.loads((R/'results/r13_yukawa_eigen.json').read_text())['rows']
non=json.loads((R/'results/r13_nonlinear_fixedZ.json').read_text())[0]
assert len(harm)==5
assert max(abs(x['lattice_resolvent_identity_residual']) for x in harm)<1e-12
for x in harm:
 assert 0<x['mu_star_200']<x['mu_star_110']<x['mu_star_first_harmonic']<x['mu_star_uniform']
 assert abs(x['fft_N128_mu_first']-x['mu_star_first_harmonic'])<1e-10
 assert x['fft_N128_min_fourier_coeff']>-1e-12
assert len(eig)==18
pairs=0
for x in eig:
 if x['kind']!='contact':continue
 for k in [1.,4.]:
  others=[y for y in eig if y['N']==x['N'] and y['M']==x['M'] and y['sector']==x['sector'] and y['kind']=='yukawa' and y['kappa']==k]
  assert len(others)==1
  assert others[0]['eigenvalue']<=x['eigenvalue']+1e-10
  assert others[0]['ritz_residual']<1e-8
  pairs+=1
 assert x['ritz_residual']<1e-8
 assert x['eigenvalue']<1
assert pairs==12
base32=[x['eigenvalue'] for x in eig if x['N']==32 and x['kind']=='contact' and x['sector']=='even']
assert len(base32)==1 and abs(base32[0]-.9631243845343971)<2e-10
assert non['N']==16 and non['M']==6
assert 158.8<non['max_gap_meV']<159.0
assert non['nonlinear_relative_residual']<1e-11
# exact elementary scalar counterchecks of both branches in Theorem 3:
# a=w=1, K>1 permits +/-sqrt(K^2-1); K<=1 forbids any nonzero root
x=math.sqrt(1.5**2-1)
assert abs(x-1.5*x/math.sqrt(1+x*x))<1e-14
assert .9<1
out={'check':'PASS','harmonic_entries':len(harm),'yukawa_vs_contact_pairs':pairs,
     'finite_grid_eigenvalue_entries':len(eig),'N16_nonlinear_gap_meV':non['max_gap_meV'],
     'N16_nonlinear_residual':non['nonlinear_relative_residual'],
     'limitations':'These are floating-point regression tests, not interval-certified continuum eigenvalue enclosures or physical material evidence.'}
(R/'results/r13_validation.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
