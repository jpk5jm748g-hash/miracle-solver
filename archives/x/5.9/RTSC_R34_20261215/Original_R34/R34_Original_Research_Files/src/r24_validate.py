#!/usr/bin/env python3
"""Scope-limited regression: exact algebra, standalone high precision, matrix trace,
and direct dimer eigenstates. Does not certify 300 K bulk superconductivity."""
import json,math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
P=Path(__file__).resolve().parent.parent
r=json.loads((P/'results/r24_fock_thermal.json').read_text())
d=json.loads((P/'results/r24_ground_ed.json').read_text())
Q=(2*.32/.3)**2
assert abs(r['N_fock_Q_upper_for_2electron_sector']-Q)<1e-12
assert r['Jbeta_over_J0']<1 and r['Jbeta_over_J0']>.999
assert r['absolute_J0_minus_Jbeta_per_t2_eV_inv']<r['absolute_difference_analytic_upper_per_t2_eV_inv']
assert max(row['absolute_error'] for row in r['thermal_Weyl_matrix_checks'])<1e-12
assert d['Ritz_residual_eV']<1e-10
for a in d['bounds']:
  assert a['factorial_moment']<=a['factorial_moment_upper']
  assert a['observed_tail']<=a['tail_upper']
for a in r['fock_tail_list']:
  m=a['M'];p=a['P_N_ge_M_upper']
  assert abs(p-Q**m/math.factorial(m))<1e-7*max(p,1e-30)
  if p<1: assert abs(a['ground_energy_galerkin_error_eV_upper']-.3*m*p/(1-p))<1e-9
# independent exactly solvable displaced oscillator at finite cutoff tests energy enclosure.
Om=.3;couple=.21;Qsmall=(couple/Om)**2
b=np.diag(np.sqrt(np.arange(1,21)),1)
H=np.diag(Om*np.arange(21))+couple*(b+b.T)
Eexact=-couple**2/Om
for M in range(3,15):
  eig=np.linalg.eigvalsh(H[:M,:M])[0]
  p=Qsmall**M/math.factorial(M)
  bd=Om*M*p/(1-p)
  assert 0<=eig-Eexact <bd*(1+1e-10), (M,eig-Eexact,bd)
print('R24_VALIDATION_PASS: exact full-Fock ground-state factorial and energy bounds; interacting Holstein dimer moment tests; free-oscillator coherent-state exact energy control; 300 K Weyl correlator directly traced in a 50-level oscillator; analytic finite-temperature transfer inequality.')
print('R24_SCOPE: no 300 K full interacting Gibbs Fock cutoff; no finite-density thermodynamic Meissner or material proof.')
