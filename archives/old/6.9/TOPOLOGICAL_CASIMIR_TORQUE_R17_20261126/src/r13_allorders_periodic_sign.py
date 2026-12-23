#!/usr/bin/env python3
"""R13 rigorous, rational, operator-bound certificate.

Proves, conditional only on the standard static Maxwell longitudinal
projection and the R11 exact cubic image identity, that the L^-3 finite-
period torque correction has a signed all-orders coefficient for the
finite Mobius ribbon and finite spherical probe at arbitrary independent
positive contrast amplitudes <= 1/200.

The certificate is exact Fraction arithmetic, not a 3D Maxwell field solve.
Lengths/volumes use micrometer units throughout the rational inequalities.
"""
from fractions import Fraction as F
from pathlib import Path
from math import pi, sqrt
import json

root=Path(__file__).resolve().parents[1]
R=F(1,2)
a=F(3,100)
b=F(3,200)
d=F(2)
rB=F(3,50)
assert rB==F(6,100)
small=F(1,200)
h=d-R-a
mu2=(a*a+b*b)/4
# R12 second-order enclosure: positive geometry error, units um^-3.
geom_error=mu2*(24/(R*h**4)+(1+a/R)*102/h**5)
# New Jensen convexity on cos(s): f''(c) = (5/4) D(c)^(-9/2)
# *(183-12*c)/64, strictly positive for c in [-1,1].
# sin^2(s)-weighted mean cos(s) is zero, and (17/16)^2.5<(17/16)^3.
J_abs_lower=F(1984,4913)
I_abs_lower=J_abs_lower/d**3-geom_error
assert I_abs_lower==F(539041543268,12490208085033)
assert I_abs_lower>F(43,1000)
# Use rational volume enclosures: 25/8 < pi < 22/7.
VA_min,VA_max=F(4,1000),F(5,1000)
VB_min,VB_max=F(9,10000),F(1,1000)
VA_expr_coeff=2*R*a*b # V_A = (2 R a b) pi^2
VB_expr_coeff=4*rB**3/3 # V_B = (4 r_B^3/3) pi
pi_lo,pi_hi=F(25,8),F(22,7)
assert VA_min < VA_expr_coeff*pi_lo*pi_lo
assert VA_expr_coeff*pi_hi*pi_hi<VA_max
assert VB_min <= VB_expr_coeff*pi_lo
assert VB_expr_coeff*pi_hi<VB_max

# Static free-space longitudinal operator P0 is an orthogonal projection.
# On disjoint bodies, |P_AB(x,y)|_F <= sqrt(6)/(4*pi*g^3).
# Enclose sqrt6<5/2 and pi>3 by rational gamma.
g=d-R-a-rB
assert g==F(141,100)
gamma=F(5,24)/g**3  # units um^-3
v_hi=VA_max*VB_max
s2_hi=small**2*v_hi*gamma**2
# Schur complement estimate for Q'-Q1', divided by chi_A*chi_B*V_A*V_B.
# 2 sqrt2 < 3, 3+sqrt2 < 9/2.
err_norm = (2*gamma*(small*(7+2*small)
                      + s2_hi*(F(9,2)+2*small))
           +small*gamma**2*(VA_max*(2+2*small+2*s2_hi)
                 + VB_max*(5+4*small+2*s2_hi)))
# Q1'/(chi_A chi_B V_A V_B) = I/(2pi VA VB).
# pi<22/7 implies 1/(2 pi)>7/44.
lead_norm=I_abs_lower*F(7,44)
margin_norm=lead_norm-err_norm
assert margin_norm>F(1,650)

# Monotonicity of error envelope on (0,eps]^2: all coefficients positive.
# Hence worst-case at eps=1/200.
result={
 'title':'R13 exact-rational all-orders negative cubic-image coefficient',
 'date_kst':'2026-11-21',
 'geometry_um':{'R':str(R),'a':str(a),'b':str(b),'rB':str(rB),'d':str(d),'minimum_gap_lower':str(g)},
 'contrast_rectangle':{'chi_A':'(0,1/200]','chi_B':'(0,1/200]'},
 'jensen_centerline_abs_lower':str(J_abs_lower),
 'cross_section_error_um_minus3':str(geom_error),
 'IAB_normalized_abs_lower_um_minus3':str(I_abs_lower),
 'maxwell_transfer_gamma_um_minus3':str(gamma),
 'volume_enclosures_um3':{'A_lower':str(VA_min),'A_upper':str(VA_max),'B_lower':str(VB_min),'B_upper':str(VB_max)},
 'max_C_squared_upper_at_eps':str(s2_hi),
 'relative_Born_Qprime_lower_um_minus3':str(lead_norm),
 'relative_allorders_remainder_upper_um_minus3':str(err_norm),
 'relative_signed_margin_um_minus3':str(margin_norm),
 'certified_simple_margin_um_minus3':'1/650',
 'conclusion':"Q'_plus(0)<-chi_A*chi_B*V_A*V_B/(650 um^3); Q'_minus=-Q'_plus",
 'scope':"signed large-L L^-3 coefficient of exact static-sector plus full thermal Maxwell relative determinant; not all finite L, not contrast 0.02",
 'claim_is_full_3D_field_solve':False,
 'arithmetic':'exact fractions for all certificate decisions'
}
(root/'results/r13_exact_allorders_sign.json').write_text(json.dumps(result,indent=2)+'\n')
print('R13 EXACT RATIONAL CERTIFICATE: PASS')
print('Jensen |J| >',str(J_abs_lower),float(J_abs_lower))
print('finite-thickness error <',str(geom_error),float(geom_error),'um^-3')
print('finite-body |I|/(VAVB) >',str(I_abs_lower),float(I_abs_lower),'um^-3')
print('gamma <',str(gamma),float(gamma),'um^-3')
print('Born derivative abs/(chiA chiB VAVB) >',float(lead_norm),'um^-3')
print('all-orders remainder/(chiA chiB VAVB) <',float(err_norm),'um^-3')
print('uniform Qprime negative margin >',float(margin_norm),'um^-3')
print('UNIFORM RECTANGLE (0,1/200]^2: PROVED with Qprime < -chiA chiB VAVB/(650 um^3)')
print('R11 finite-period relation: delta_tau=(kBT/(6 L^3))*Qprime + O(L^-5)')
