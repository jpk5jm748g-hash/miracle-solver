#!/usr/bin/env python3
"""Independent numeric consistency checks for constructive R21 model witness."""
import json, math
from pathlib import Path
import numpy as np
from r21_microscopic_witness import setup,meanfield,OMEGA,G,KB,T
root=Path(__file__).resolve().parent.parent
scan=json.loads((root/'results/r21_param_scan.json').read_text())
lin=json.loads((root/'results/r21_pairing_linear.json').read_text())
nonlin=json.loads((root/'results/r21_constructive_screen.json').read_text())['data']
thermo=json.loads((root/'results/r21_free_energy.json').read_text())['data']
second=json.loads((root/'results/r21_secondary_gaussian.json').read_text())
assert len(scan)==25 and len(lin['grid'])==12 and len(nonlin)==5
assert min([p['eigenvalue'] for p in lin['grid'] if p['T']==300])>1.89
assert max([p['eigen_residual'] for p in lin['grid']])<1e-9
assert 1205<lin['estimated_meanfield_Tc_N32_K']<1208
for d in nonlin:
 assert d['full_V_pairing_residual_eV']<3e-12
 assert abs(d['density_residual'])<1e-10
 assert all(x>0 for x in d['full_V_curvature_frozen_pair_KxKyKz_eV'])
 assert d['V_onsite_eV']<0
 # Every electron--phonon attraction and vacuum hopping derives from g/Omega/sigma.
 S=d['S2'];C=d['nearest_overlap'][0];V=d['V_onsite_eV'];u=.086
 identity=(u-V)/(2*OMEGA)*(1-C/S)
 assert abs(-math.log(d['t_vac_eV'][0]/d['t_bare_eV'][0])-identity)<2e-13
 assert abs(d['V_offsite_induced_l1_bound_eV']-2*G*G/OMEGA*(1-S))<1e-14
for x,y in zip(thermo,[d for d in nonlin if d['N']>=32]):
 assert x['N']==y['N']
 assert x['condensation_free_energy_difference_per_cell_eV']<-.015
 for i in range(3):
  k_direct=x['full_V_curvature_frozen_pair_KxKyKz_eV'][i]
  k_fd=x['peierls_twist_fixedDelta_results'][i*3+1]['stiffness_eV']
  assert abs(k_fd-k_direct)<5e-7,(i,k_direct,k_fd)
assert abs(thermo[-1]['normal_curvature_KxKyKz_eV'][0])<1e-9
for d in second:
 assert d['sigma_sites']==.35 and d['full_V_pairing_residual_eV']<1e-11
 assert min(d['full_V_curvature_frozen_pair_KxKyKz_eV'])>.04
assert abs(second[-1]['full_V_pairing_Delta_mean_eV']-.089798982791)<1e-9
print('R21 validation PASS: 25-parameter survey, full-Coulomb gap, 2 Gaussian witness families, free energy, three positive phase curvatures, Lang--Firsov identities, finite-difference response.')
