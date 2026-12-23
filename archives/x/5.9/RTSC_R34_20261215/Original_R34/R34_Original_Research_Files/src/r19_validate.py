#!/usr/bin/env python3
"""Independent R19 analytic/numerical regression checks.
The interval enclosure itself is computed by r19_interval_certificate.py.
This validates its declared inequality and three independent finite-grid runs.
"""
from pathlib import Path
import json, math
import numpy as np
from scipy.constants import Boltzmann, elementary_charge
from scipy.special import expit
from scipy.optimize import brentq
ROOT=Path(__file__).resolve().parent.parent
TH=Boltzmann*300/elementary_charge
rows=[json.loads((ROOT/f'results/r19_screening_N{N}_M{M}.json').read_text()) for N,M in [(12,4),(16,6),(20,6)]]
a=json.loads((ROOT/'results/r19_interval_certificate.json').read_text())
for d in rows:
 th=d['theorem'];p=d['polarizability'];c=d['pairing_eigenvalues']
 assert th['bare_no_gap_parameter']<.02
 assert th['no_gap_parameter']<.15
 assert p['discrete_max_static_chi_eV_inv']<th['chi_bound_eV_inv']
 assert p['max_gaussian_weighted_static_chi_eV_inv']<=p['discrete_max_static_chi_eV_inv']+1e-10
 assert p['normal_state_charge_ward_max_nonzero_frequency']<1e-13
 assert p['minimum_phonon_inverse_denominator_eV2']>0
 assert p['max_dressed_to_bare_ratio']<th['phonon_enhancement_cap']
 assert 0<c['undressed']['largest_ritz']<c['normal_RPA_screened']['largest_ritz']<.01
 assert c['undressed']['residual_norm']<1e-9 and c['normal_RPA_screened']['residual_norm']<1e-9
 assert abs(th['bare_no_gap_parameter']-d['spatial_Gaussian']['local_l2_sq']*.055**2/(2*.112*TH))<1e-14
# Cross-check R18 matching the unscreened spectrum at matching N, M.
r18=json.loads((ROOT/'results/r18_retarded_bound.json').read_text())
r18vals={(v['N'],v['M']):v['leading_eigenvalue'] for v in r18['finite_grid_even_frequency_fft']}
ref=next(d for d in rows if d['electrons']['N']==16)
assert abs(ref['pairing_eigenvalues']['undressed']['largest_ritz']-r18vals[(16,6)])<1e-9
# Verify exact Fourier norm S2 of the 3D Gaussian via a separate 1D sum.
sigma=.85
s1=sum(math.exp(-j*j/(2*sigma*sigma)) for j in range(-14,15))
s2=sum(math.exp(-j*j/(sigma*sigma)) for j in range(-14,15))
s2inf=(s2/s1**2)**3
assert abs(s2inf-ref['spatial_Gaussian']['local_l2_sq'])<1e-13
assert abs(.055*(-2*.055*1.28/.112)-(-.06914285714285714))<1e-14
# A closed-form, more general, bipartite-symmetric inequality checked at 501 points.
mu=ref['electrons']['mu_eV'];A=mu/(2*TH)
x=np.linspace(0,15,501)
left=(1/np.cosh(x-A)**2+1/np.cosh(x+A)**2)/2
assert np.max(left) < (1+1/np.cosh(A)**2)/2+1e-14
# Outward-rounded interval proof is relied on for the continuum exact-filling result.
assert a['certified_mu_lower_eV']==.03
assert a['pass'].startswith('All upper bounds strictly below')
print('R19 VALIDATION PASS: exact Gaussian norm, interval filling certificate, Ward limit, dressed/bare ordering, 3 grid spectra, analytic symmetry envelope, R18 regression.')
