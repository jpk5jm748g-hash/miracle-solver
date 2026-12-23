#!/usr/bin/env python3
"""Exact symbolic 3D torus trial-mode integral; no mesh extrapolation."""
import json
from pathlib import Path
import sympy as sp
R,a,E,rho,g = sp.symbols('R a E rho g', positive=True)
S = sp.sqrt(R**2-a**2)
volume = 2*sp.pi**2*R*a**2
weighted = 4*sp.pi**2*(R-S)
ratio1=sp.simplify(weighted/volume)
ratio2=2/(R*(R+S))
assert sp.simplify(ratio1-ratio2)==0
upper = sp.simplify(g/rho+E*ratio1/(4*rho))
lower = (g+E/(4*(R+a)**2))/rho
subs={R:2,a:sp.Rational(1,2),E:1,rho:1,g:1}
low=sp.simplify(lower.subs(subs))
up=sp.simplify(upper.subs(subs))
assert low==sp.Rational(26,25)
assert sp.simplify(up-(1+(4-sp.sqrt(15))/2))==0
assert sp.simplify(up-low)>0
result={'exact_smooth_torus_volume':'2*pi**2*R*a**2',
        'exact_integral_inverse_azimuthal_metric':'4*pi**2*(R-sqrt(R**2-a**2))',
        'exact_metric_ratio':'2/(R*(R+sqrt(R**2-a**2)))',
        'odd_scalar_continuum_lower_at_R2_a_half':str(low),
        'odd_scalar_continuum_upper_at_R2_a_half':str(up),
        'odd_scalar_continuum_upper_decimal':str(sp.N(up,45)),
        'limitations':'scalar guided flat-bundle elasticity, Neumann outer wall, not a certified full-vector Hooke joint'}
p=Path(__file__).resolve().parents[1]/'results'/'r11_scalar_torus_exact.json'
p.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
