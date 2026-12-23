#!/usr/bin/env python3
"""Independent symbolic certificate for the R10 single-torus continuum design.

Uses exact rigid-mode moments; does not substitute for a quantitative
Korn eigenvalue interval or a certified smooth-domain FEM solve.
"""
import json
import sympy as s
from pathlib import Path
R=s.Rational(2)
a=s.Rational(1,2)
d=s.Rational(1,16)
r=s.Rational(1,64)
V=2*s.pi**2*R*a*a
I=V*(R*R/s.Integer(2)+5*a*a/s.Integer(8))
ball=4*s.pi*r**3/3
A=s.simplify(1/V+(R*R-d*d)/I)
assert V==s.pi**2
assert s.simplify(I/V)==s.Rational(69,32)
assert s.simplify(A)==s.Rational(525,184)/s.pi**2
assert 2*r<2*d
assert d**2/(2*R)+r<a
# tau>0 from Korn on a connected smooth bounded domain. Put
# N=M=1/volume(ball), delta<=A*tau/(4N), alpha<=A*delta/(4MN).
# For this range, the continuum cross self-energy obeys
# h >= alpha^2*A/(2*delta)>0, regardless of the high elastic modes.
certificate={
  'geometry':'smooth Euclidean solid torus R=2 a=1/2',
  'local_patches':'balls centered at (2,+/-1/16,0), radius 1/64, both strictly interior and disjoint',
  'volume_exact':str(V),
  'rigid_rotational_moment_Ix_Iy_exact':str(I),
  'rigid_cross_projector_A_exact':str(A),
  'rigid_cross_projector_A_decimal':float(A),
  'patch_volume_exact':str(ball),
  'N_equals_M_exact':str(1/ball),
  'positive_elastic_Korn_gap_symbol':'tau>0',
  'free_internal_foundation':'W0=z0+delta, z0=2',
  'design_range_delta':'0<delta<=A*tau/(4*N)',
  'design_range_alpha':'0<alpha<=A*delta/(4*M*N)',
  'strict_exact_green_cross_lower':'h>=alpha**2*A/(2*delta)>0',
  'matched_lead':'gamma=h>0',
  'port_ground':'kp=2*m-alpha+s>0 if m>alpha/2',
  'no_direct_port_port_connection':True,
  'continuous_elasticity_spectral_gap_computed':False,
  'device_realized':False
}
assert float(A)>0
out=Path(__file__).resolve().parents[1]/'results'/'r10_continuum_rigid_certificate.json'
out.parent.mkdir(exist_ok=True)
out.write_text(json.dumps(certificate,indent=2)+'\n')
print(json.dumps(certificate,indent=2))
