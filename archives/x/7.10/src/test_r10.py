#!/usr/bin/env python3
"""R10 exact rational and FEM smoke/regression verification."""
from __future__ import annotations
import json
from pathlib import Path
from fractions import Fraction
import numpy as np
from r10_no_bypass import run, rational_network, gaussian_ground_certificate
import subprocess,sys

subprocess.run([sys.executable, str(Path(__file__).parent/'r10_continuum_rigid_certificate.py')], check=True, capture_output=True)
r=rational_network()
assert r['direct_port_to_port_spring'] is False
assert r['swap_efficiency_exact']=='1'
g=gaussian_ground_certificate()
assert Fraction(g['bound_if_abs_ej_le_3_over_5000']) > Fraction(999999,1000000)
result=run()
f=result['single_connected_torus_FEM_only']
assert f['full_DOF']==326 and f['direct_port_coupling'] is False
assert f['selfenergy_12']>0
assert f['scattering_difference_from_iP']<1e-9
assert f['independent_326_direct_vs_schur_difference']<1e-9
assert f['fem_to_smooth_torus_error_certified'] is False
print('R10 exact rigid-projector continuum geometry: PASS')
print('R10 exact rational network: PASS')
print('R10 Gaussian ground certificate: PASS')
print('R10 single-torus FEM direct-vs-Schur numerical comparison: PASS')
print('R10 full smooth-domain FEM certification: NOT CLAIMED')
