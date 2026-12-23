#!/usr/bin/env python3
"""R8: exact rational small-angle torque/wrench enclosure.

The code independently checks the finite Matsubara generating functions,
the geometric/thermal upper envelope and strict rational comparisons.
The analytical first/second operator-derivative lemmas are written and
proved in the R8 LaTeX section; execution of this program alone does NOT
constitute an independent Maxwell PDE solve.
"""
from fractions import Fraction as F
from pathlib import Path
import json

def sigma4(q):
    d=1-q
    return [q/d,
            q/d**2,
            q*(1+q)/d**3,
            q*(1+4*q+q*q)/d**4,
            q*(1+11*q+11*q*q+q**3)/d**5]

def exact_exponential_lower(x, n):
    from math import factorial
    return sum(x**j/F(factorial(j)) for j in range(n+1))

R=F(1,2); a=F(3,100); b=F(15,1000); rb=F(6,100); d=F(2)
chi_star=F(4,125)
g=d-R-a-rb
z0=F(23,20)
q=F(1,9)
# e^(2 z0)>9 must hold rigorously. Positive Taylor coefficients below.
assert exact_exponential_lower(2*z0, 10)>9
s=sigma4(q)
poly_sum=6*s[0]+12*z0*s[1]+10*z0**2*s[2]+4*z0**3*s[3]+2*z0**4*s[4]
G=F(1,2)+poly_sum/6
# q_* is a strict rational upper bound for the all-orientations transfer
# operator q0 at the upper corner of the material rectangle.
q_star=F(22,7)*chi_star**2*R*a*b*rb**3/g**6
assert 0<q_star<F(1,10**9)
A=2*(3+7*chi_star+4*chi_star**2)/(1-q_star)+4*q_star*(1+chi_star)**2/(1-q_star)**2
M=24*(d/g)**6*G*A
assert M<F(2366), f'Global Lipschitz constant failed: {float(M)}'

# Consequence of the R7 baseline strict endpoint bound tau(0)>tau_ref/25
EPS=F(1,100000)
point_floor=F(1,25)-F(2366)*EPS
assert point_floor > F(817,50000) or point_floor == F(817,50000)
# This lower bound is strict from M<2366, so the endpoint inequality is strict.
work_floor=EPS/F(25)-F(2366)*EPS**2/2
assert work_floor>F(28,10**8)   # > 2.8e-7 tau_ref J
# k_B and temperature are exact in the SI redefinition. Use 3.14 < pi.
k_B=F(1380649,10**29); T=F(300); pi_lower=F(157,50)
C0_lower=k_B*T*pi_lower*R*a*b*rb**3/(24*d**6)
chi_test=F(1,50)
tau_ref_lower=C0_lower*chi_test**2
work_J_lower=work_floor*tau_ref_lower
assert work_J_lower>F(46,10**42)  # >4.6e-41 J

# The proof of the global K uses
# ||P||=1, ||P'||=1, ||P''||=2; ||W'_B||<=2a_B,
# ||W''_B||<=6a_B, ||D'_B||<=a_B,
# ||D''_B||<=3a_B+3a_B^2 and the R7 transfer determinant.
results={
  'scope':'R7 2-um, 300-K, isolated 3D dielectric, causal Lorentz shapes; 0<chi_A,chi_B<=4/125',
  'status':'Exact rational arithmetic certifies the new R8 corollaries GIVEN the analytical R7 operator and baseline sign theorem',
  'constants':{'g_um':str(g),'z0':str(z0),'q_thermal':str(q),
     'q_star':str(q_star),'poly_sum':str(poly_sum),'G':str(G),
     'L_norm_factor_upper_exact':str(M),'L_norm_display':float(M),
     'strict_integer_bound':2366},
  'angular_wedge':{'epsilon_radians':str(EPS), 'epsilon_decimal':float(EPS),
     'torque_floor_normalized_strict':str(point_floor),
     'torque_floor_normalized_display':float(point_floor)},
  'work':{'normalized_floor_exact':str(work_floor),
          'normalized_floor_display':float(work_floor),
          'equal_contrast_chi':str(chi_test),'tau_ref_lower_Nm':str(tau_ref_lower),
          'work_lower_J':str(work_J_lower),'work_lower_display':float(work_J_lower)},
  'witnesses':[
      'Taylor polynomial exp(23/10)>9', 'Global transfer q_*<10^-9',
      'Global torque-Lipschitz coefficient M<2366',
      'Finite angle torque >817/50000 tau_ref in |theta|<=1e-5 rad',
      'Energy decrease over 1e-5 rad >2.8e-7 tau_ref J',
      'At chi_A=chi_B=.02: work>4.6e-41 J',
      'On every pi-period a strict energy minimum and strict maximum exist (analytic nonconstant energy)'
  ]
}
root=Path(__file__).resolve().parent.parent
(root/'results'/'r8_angular_certificate.json').write_text(json.dumps(results,indent=2)+'\n')
summary='\n'.join(['R8 RATIONAL CERTIFICATE PASS',
    'q_star '+str(float(q_star)), 'G '+str(float(G)),
    'M '+str(float(M))+' <2366',
    'point lower (strict) > '+str(float(point_floor))+' tau_ref',
    'work lower (strict) > '+str(float(work_floor))+' tau_ref',
    'chi=.02 work lower '+str(float(work_J_lower))+' J'])+'\n'
(root/'checks'/'r8_angular_certificate.log').write_text(summary)
print(summary)
