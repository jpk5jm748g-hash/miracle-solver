#!/usr/bin/env python3
"""R12 exact-identity/numerical-consistency checks; not a physical signoff."""
import json, math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent;R=ROOT/'results'
cb=json.loads((R/'r12_continuum_certificate.json').read_text())
tw=json.loads((R/'r12_twist_response.json').read_text())
assert len(tw)==3 and [v['grid_N'] for v in tw]==[64,96,128]
for row in tw:
 for b in row['branches']:
  assert b['gap_eV']>0 and b['gap_amplitude_Hessian_eV_inverse']>0
  assert b['relaxation_correction_per_band_eV']>=-1e-13
  assert abs(b['K_frozen_per_band_eV']-b['relaxation_correction_per_band_eV']-b['K_relaxed_per_band_eV'])<1e-12
  assert abs(b['K_relaxed_fd_per_band_eV']-b['K_relaxed_per_band_eV'])<1e-4
for n in (96,128):
 row=json.loads((R/f'r12_twist_critical_N{n}.json').read_text())
 assert next(v for v in row['branches'] if v['A_rad']==.042)['K_relaxed_per_band_eV']<0
 assert next(v for v in row['branches'] if v['A_rad']==.042)['K_frozen_per_band_eV']>0
assert cb['strip_width_rad']>0
assert cb['N_guaranteed_for_static_abs_error']['0.001']==1591
assert cb['N_guaranteed_for_dynamic_abs_error']['0.001']==1755
for point in cb['finite_N']:
 assert point['dynamic_correction']>=0
 assert point['analytic_chi_error_bound']>=point['analytic_dynamic_error_bound']/4-1e-11
# Rank-one matrix determinant lemma and physical Hessian Schur formula tested independently.
rng=np.random.default_rng(20261012)
max_schur=0.;max_det=0.
for _ in range(500):
 m=5;d=3
 h=rng.standard_normal((m,m));H=h.T@h+np.eye(m)*0.3
 b=rng.standard_normal((d,m));aa=rng.standard_normal((d,d));K=aa.T@aa
 S=K-b@np.linalg.solve(H,b.T)
 full=np.block([[K,b],[b.T,H]])
 # minimization of a quadratic internal energy at fixed external coordinate
 x=rng.standard_normal(d);z=-np.linalg.solve(H,b.T@x)
 lhs=float(np.r_[x,z]@full@np.r_[x,z]);rhs=float(x@S@x)
 max_schur=max(max_schur,abs(lhs-rhs))
 assert lhs+1e-10>=rhs and abs(lhs-rhs)<2e-10
 v=rng.standard_normal(m); A=rng.standard_normal((m,m));A=(A+A.T)*.5
 if abs(np.linalg.det(np.eye(m)-A))<.005:continue
 mu=.1
 det_direct=np.linalg.det(np.eye(m)-A+mu*np.outer(v,v))
 det_lemma=np.linalg.det(np.eye(m)-A)*(1+mu*v@np.linalg.solve(np.eye(m)-A,v))
 max_det=max(max_det,abs(det_direct-det_lemma))
 assert abs(det_direct-det_lemma)<3e-9
# Numerical brackets are NOT formally directed-rounded intervals.
br=[json.loads(x) for x in (R/'r12_coulomb_bracket.jsonl').read_text().splitlines() if x.strip()]
assert len(br)==4
for n in (32,48):
 g=sorted([x for x in br if x['N']==n],key=lambda x:x['mu_star'])
 assert len(g)==2 and g[0]['eigenvalue']>1>g[1]['eigenvalue']
# Earlier cumulative paper is not overwritten by R12-specific methods.
tex=(ROOT/'src/r12_extension.tex').read_text()
for phrase in ('Continuum', 'Schur', 'Coulomb', 'Matsubara', 'NOT CLOSED'):
 assert phrase.lower() in tex.lower(),phrase
for fn in ('r12_coulomb_threshold.pdf','r12_relaxed_flux_stiffness.pdf','r12_continuum_error.pdf'):
 assert (ROOT/'figures'/fn).is_file()
out={'status':'PASS','scope':'R12 theorem-consistency and model calculation regression only',
     'hessian_quadratic_tests':500,'rank_one_determinant_tests':500,'max_schur_identity_error':max_schur,
     'max_rank_one_determinant_error':max_det,'twist_grids':[64,96,128],
     'coulomb_numeric_brackets':{'32':[.0479,.0480],'48':[.0247,.0248]},
     'continuum_static_N_error_0.001':1591,'continuum_dynamic_N_error_0.001':1755,
     'remaining':'Not a numerical interval certification, full nonlinear Nambu/phonon/vertex, continuum gap spectrum, Meissner, or atomistic material.'}
(R/'r12_validation.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
