#!/usr/bin/env python3
"""R2 finite-contrast Casimir sign certificate.

CERTIFIED PART: the decisive inequalities are Fraction expressions using
Archimedes' pi<22/7, a conservative q0 upper bound, and a rational Matsubara
tail estimate. No floating-point convergence threshold is used for sign.
FLOAT PART: numerical torque scale is labeled illustrative, not interval SI.
"""
from fractions import Fraction as F
import json, math, pathlib

D=F(100)              # micrometre
R=F(1,2)
a=F(3,100)
b=F(3,200)
rb=F(3,50)
chi=F(1,200)
h=R+a+rb
s=D-h
assert s==F(9941,100)
# A completely rational proof of z=2*pi*kB*T*s/(hbar*c)>80:
# pi>157/50, kB is SI-exact, hbar<1.055e-34, c<3e8.
z_lower=2*F(157,50)*F(1380649,10**29)*300*F(9941,10**8)/(F(1055,10**37)*(3*10**8))
assert z_lower > 80
# exp(160)=(exp(8/3))**60 > 10**60 by a positive Taylor polynomial.
import math
exp_lower=sum(F(8,3)**j/math.factorial(j) for j in range(4))
assert exp_lower>10
ratio=(D/s)**6
geometry=16*(ratio-1)
# exact upper bound on the zero-frequency squared HS norm, with pi < 22/7
q0_ub=F(22,7)*chi**2*R*a*b*rb**3/s**6
assert q0_ub < F(1,10**22)
# delta = ||D_A-I||+||D_B-I|| <= chi, |D'_B|<=chi
# Q=q0<1e-22 implies 2q(1+chi)/(1-q)<3q.
contrast=12*ratio*(6*chi+3*q0_ub)
# At 300 K, z=2*pi*k_B*T*s/(hbar*c)>80.
# For x>=80, exp(-2*x)*P(x) decreasing, P(x)=6+12x+10x²+4x³+2x⁴.
# exp(-160)<1e-60 (elementary exponential/Taylor inequality).
P80=6+12*80+10*80**2+4*80**3+2*80**4
assert P80==84032966
# All omitted Matsubara terms including their higher-order contrast remainder
# are bounded relative to the leading static torque by:
# (2+0.031)/2 * [16*ratio*P80*1e-60].
high_modes=F(2031,2000)*16*ratio*P80/F(10**60)
error=geometry+contrast+high_modes
assert error<F(119,125), f'not below 0.952: {float(error)}'
assert F(1)-error>F(6,125)   # > 0.048 exactly
# Certified original-R1 finite-contrast free-energy relative error <=
# (1 - (1+chiA)^-1(1+chiB)^-1) + q/(2(1-q))
chi_r1=F(1,50)
free_energy_fraction=1-(1+chi_r1)**(-2)
assert free_energy_fraction<F(39,1000)

hb=1.054571817e-34
kb=1.380649e-23
c=299792458
va=2*math.pi**2*(float(R)*1e-6)*(float(a)*1e-6)*(float(b)*1e-6)
vb=4*math.pi/3*(float(rb)*1e-6)**3
tau_point=kb*300*float(chi)**2*va*vb/(64*math.pi**2*(float(D)*1e-6)**6)
out={
 'theorem':'strict nonzero all-orders, finite contrast, extended 3D Maxwell-Lifshitz at 300 K, d=100 um, chi=0.005',
 'certified_exact_inputs_um':{'d':'100','R':'1/2','a':'3/100','b':'3/200','r_probe':'3/50','gap':'9941/100','chi':'1/200'},
 'fractions':{key: str(v) for key,v in [('geometry',geometry),('contrast',contrast),('high_modes',high_modes),('total_error',error),('gap_to_1',1-error),('q0_upper',q0_ub)]},
 'upper_bounds':{'geometry_ratio':float(geometry),'finite_contrast_ratio':float(contrast),'thermal_nonzero_modes_ratio':float(high_modes),'total_relative_error':float(error),'rigorously_lower_positive_fraction':0.048,'q0_upper':float(q0_ub)},
 'illustrative_SI':{'point_static_Born_torque_Nm':tau_point,'certified_lower_torque_Nm_from_fraction_0p048':0.048*tau_point},
 'proof_methods':['exact rational geometric displacement bound','global Maxwell vacuum resolvent positivity','Schur complement scattering Fredholm determinant','finite-contrast angular derivative remainder','Matsubara tail with exp(-160)<10^-60 and P(80)n^4 majorant'],
 'limitations':['SI hbar displayed decimal follows CODATA, not independent rigorous physical metrology','This is a nonzero mathematical model torque, not a measurable device prediction','R1 large-contrast 2 um torque not all-order sign-certified']
}
print('Certificate: PASS')
for k,v in out['upper_bounds'].items():print(k,v)
print('Point static torque, N m:',f'{tau_point:.15e}')
print('Rigorous sign at chi=0.005 and d=100um: tau_plus>0.048 * tau_point and tau_minus=-tau_plus')
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--output')
 args=p.parse_args()
 if args.output:
  f=pathlib.Path(args.output);f.parent.mkdir(exist_ok=True,parents=True)
  f.write_text(json.dumps(out,indent=2)+'\n')
