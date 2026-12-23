#!/usr/bin/env python3
"""Precise R14 regression / local theorem checks (not physical signoff)."""
import json,math
import numpy as np
from pathlib import Path
from r14_ward_feedback import run,feedback
ROOT=Path(__file__).resolve().parent.parent
w=json.load(open(ROOT/'results/r14_ward_feedback.json'))
c=json.load(open(ROOT/'results/r14_coupled_eliashberg.json'))
assert w['matsubara_crosscheck']['absolute_difference']<1e-9
assert all(r['bare_density_bubble_eV_inverse']>0 for r in w['bare_bubble'])
assert len(c)==2 and c[0]['mu_star']==0 and c[1]['mu_star']==.12
assert c[0]['relative_Phi_residual']<3e-8 and c[0]['relative_Z_residual']<3e-8
assert 40<c[0]['max_gap_meV']<55 and c[0]['max_Phi_meV']>100
assert c[1]['normal_branch_decay'] and c[1]['max_gap_meV']<1e-4
# The normal branch Phi=0, Z=Znormal is an exact solution of both updates.
assert c[1]['max_ZminusZnormal']<1e-10
roots=w['toy_disconnected_positive_roots']
assert 0<roots[0]<1<roots[1]<4
for x in roots:assert abs(feedback(x)[2])<1e-12
assert feedback(0)[0]/feedback(0)[1]<1
# Gauge identity in Nambu Pauli matrices on independently sampled inputs.
t0=np.eye(2,dtype=complex);t1=np.array([[0,1],[1,0]],complex)
t2=np.array([[0,-1j],[1j,0]],complex);t3=np.diag([1,-1]).astype(complex)
rng=np.random.default_rng(15519); maxres=0
for j in range(500):
 wn,wl=rng.normal(size=2);wl=abs(wl)+.01
 Za,Zb=rng.uniform(.4,7,size=2);Pa,Pb=rng.normal(size=2);xi=rng.normal()
 G0=1j*wn*Za*t0-xi*t3-Pa*t1;G1=1j*(wn+wl)*Zb*t0-xi*t3-Pb*t1
 actual=t3@G1-G0@t3
 expect=1j*((wn+wl)*Zb-wn*Za)*t3-1j*(Pa+Pb)*t2
 maxres=max(maxres,float(np.max(abs(actual-expect))))
assert maxres<1e-13
summary={'ward_pauli_random_trials':500,'max_matrix_residual':maxres,'matsubara_analytic_crosscheck_abs':w['matsubara_crosscheck']['absolute_difference'],
 'toy_nonzero_roots':roots,'coupled_Z_Phi_noncoulomb_meV':c[0]['max_gap_meV'],
 'coulomb_case_status':'numerical decay to normal: not global uniqueness theorem',
 'scope':'Verified R14 model-level results, not full conserving microscopic phase or material'}
(ROOT/'results/r14_validation.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
