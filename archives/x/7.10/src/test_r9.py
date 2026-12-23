#!/usr/bin/env python3
"""Independent exact arithmetic and symbolic regression for R9."""
from fractions import Fraction as F
import sympy as s
from r9_schur_scattering import rational_cert,run

ep,em=s.symbols('ep em',real=True)
I=s.I
ap=-1+ep;am=1+em
Sp=(ap-I)/(ap+I);Sm=(am-I)/(am+I)
T=s.factor(s.expand_complex(((Sp-Sm)/2)*s.conjugate((Sp-Sm)/2)))
R=s.factor(s.expand_complex(((Sp+Sm)/2)*s.conjugate((Sp+Sm)/2)))
assert s.simplify(T-(ap-am)**2/((ap**2+1)*(am**2+1)))==0
assert s.simplify(R-(ep-em+ep*em)**2/((ap**2+1)*(am**2+1)))==0
assert s.simplify(T+R-1)==0
assert s.simplify(T.subs({ep:F(1,10),em:F(1,10)})-s.Rational(40000,40001))==0
rat=rational_cert()
assert rat['untuned_eta_lower_fraction']=='517536358799/517536720000'
res=run()
assert res['positive_port_ground_tuned']>0 and res['positive_port_cross_spring_tuned']>0
assert res['tuned_error_from_i_swap_operator_norm']<1e-12
print('R9 symbolic identities, exact rational lower bound, 3D FEM Schur reconstruction, passivity and scattering: PASS')
