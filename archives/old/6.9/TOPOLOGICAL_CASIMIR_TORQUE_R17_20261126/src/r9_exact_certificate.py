#!/usr/bin/env python3
"""R9 exact rational enhancement of R7/R8 analytic endpoint certificates.
Does not solve Maxwell numerically: requires published R7/R8 operator inequalities.
All sign-deciding inequalities use Python Fraction, including SI lower enclosures.
"""
from pathlib import Path
from fractions import Fraction as F
import json

root=Path(__file__).resolve().parent.parent
results=root/'results'; checks=root/'checks'
r7=json.loads((results/'r7_endpoint_032.json').read_text())
r8=json.loads((results/'r8_angular_certificate.json').read_text())
B=F(r7['born_lower']); S=F(r7['scatt_upper'])
A=B-S
K=F(r8['constants']['L_norm_factor_upper_exact'])
assert A>F(1,25) and 0<K<F(2366)
eps_opt=A/K
work_opt=A*A/(2*K)
eps0=F(11,625000)  # 17.6 microradians
floor0=A-K*eps0
work0=A*eps0-K*eps0**2/2
assert eps0<eps_opt
assert floor0>F(1,10000)
assert work0>F(368,10**9)
assert work_opt>work0
# In every pi-period, the integral of the torque is 0.
# On [-eps_opt,+eps_opt], integral torque > 2*work_opt*tau_ref.
# The complementary angular interval has length pi-2*eps_opt.
# Using pi < 22/7 gives a conservative lower bound on the necessary
# magnitude of at least one negative torque elsewhere.
negative_amplitude_lower=F(7,11)*work_opt
assert negative_amplitude_lower>F(23,10**8)
# Physical scale: all geometry lengths expressed in um; ratios homogeneous.
R,a,b,rb,d = F(1,2),F(3,100),F(3,200),F(3,50),F(2)
chi=F(1,50); kB=F(1380649,10**29);T=F(300)
pi_lower=F(157,50)
ref_lower=kB*T*chi**2*pi_lower*R*a*b*rb**3/(24*d**6)
si_work_lower=work0*ref_lower
assert si_work_lower>F(605,10**43) # 6.05e-41 J
# Original R8 comparison
old_eps=F(1,100000)
assert eps_opt/old_eps>F(176,100)
old_work=old_eps/F(25)-F(2366)*old_eps**2/2
assert work0/old_work>F(130,100)
record={
 'scope':'R7 full independent chi rectangle, fixed 2um, 300K, causal Lorentz dielectric; R8 full all-orders angular bound',
 'dependency':'R7 R8 source inequalities only; not an independent Maxwell PDE simulation',
 'exact':{'B':str(B),'S':str(S),'A':str(A),'K':str(K),
          'eps_star':str(eps_opt),'optimal_work_norm':str(work_opt),
          'eps0':str(eps0),'torque_floor_eps0':str(floor0),
          'work_eps0':str(work0), 'negative_amplitude_floor_from_pi_upper':str(negative_amplitude_lower),
          'pi_upper':'22/7','pi_lower':'157/50',
          'ref_lower_si':str(ref_lower),'work_eps0_lower_si':str(si_work_lower)},
 'decimal':{'A':float(A),'K':float(K),'eps_star_rad':float(eps_opt),
            'eps0_rad':float(eps0),'torque_floor_normalized':float(floor0),
            'work_eps0_normalized':float(work0),'work_opt_normalized':float(work_opt),
            'negative_amplitude_floor':float(negative_amplitude_lower),
            'work_eps0_si_lower_J':float(si_work_lower),
            'sector_extension_ratio':float(eps_opt/old_eps),
            'work_improvement_ratio_eps0':float(work0/old_work)},
 'certified_comparisons':['A>1/25','K<2366','eps0<eps_star','torque floor eps0>1e-4',
        'work eps0>3.68e-7 tau_ref','at least one negative torque <-2.3e-7 tau_ref',
        'chi=.02, work>6.05e-41 J','eps_star>1.76*R8 eps','work_eps0>1.30*R8 lower work']}
(results/'r9_exact_certificate.json').write_text(json.dumps(record,indent=2)+'\n')
log='\n'.join(['R9 EXACT RATIONAL CERTIFICATE PASS',
  f'A={float(A):.15g}; K={float(K):.15g}',
  f'eps_star={float(eps_opt):.15g} rad',
  f'eps0 torque floor={float(floor0):.15g} tau_ref',
  f'eps0 work>{float(work0):.15g} tau_ref',
  f'optimized affine work>{float(work_opt):.15g} tau_ref',
  f'forced negative excursion magnitude > {float(negative_amplitude_lower):.15g} tau_ref',
  f'work for equal chi=.020 > {float(si_work_lower):.15g} J',
  'Proof of inverse torque excursion: pi-periodic equilibrium free energy; integral over period is zero.',
  'No independent finite-contrast Maxwell 3D T-matrix or finite-L torus certification is implied.'])+'\n'
(checks/'r9_exact_certificate.log').write_text(log)
print(log)
