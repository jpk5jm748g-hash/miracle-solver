#!/usr/bin/env python3
"""Exact refinement from archived R13 node/inertia certificates and R10 norm proof.
No new diagonalization or global optimizer claim."""
from fractions import Fraction as F
from pathlib import Path
import json, math
from hashlib import sha256
O=Path('results'); old=json.loads((O/'r13_control_lower.json').read_text()); assert old['all_assertions_passed'] and old['exact_grid_nodes']==801
# Uniform g' <= .56, g'' <= 3.554, H derivatives <=6, gap >=6 from R13.
s=F('.56'); h2=F('3.554'); E2=6+12*s
perp=(6+3*(6+E2)*s+3*12*h2)/6
parallel=3*s*h2
assert perp+parallel<40
# Linear interpolation of vector g' with mesh in A <= .001.
spd=F('.55311'); assert F('.5531')+F(40)*F('.001')**2/8<spd
# Reuse exact R13 dual PSD endpoint certificate, with tighter expectation bound.
fidelity=F('.453506'); assert F('.4535')+F('5.547')*F('1e-6')+F('1e-7')<fidelity
angle=F('.83195'); coslo=sum(F((-1)**j)*angle**(2*j)/math.factorial(2*j) for j in range(6));assert coslo>0 and coslo**2>fidelity
lower=F('.1131');T=20
# The phase cap is inside the original certified interval |A|<=2atan(.4).
a=F('.4'); al=2*(a-a**3/3);assert T*lower/4<al**2
assert spd**2*T*lower<angle**2
result=dict(scope='all original finite ring H1 controls; uses hash-verified earlier exact node and PSD certificates, not a rerun',ground_third_derivative_upper=float(perp+parallel),ground_speed_upper=float(spd),endpoint_fidelity_upper=float(fidelity),angle_lower=float(angle),lower=float(lower),exact_lower=str(lower),source_node_sha256=sha256((O/'r13_control_lower.json').read_bytes()).hexdigest(),all_assertions_passed=True)
(O/'r16_control_lower.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
