#!/usr/bin/env python3
from __future__ import annotations
from fractions import Fraction as F
from r6_shell_certificate import compute, exp_lower

cert=compute()
assert F(cert['eigenvalue_upper_s_minus2_exact'])==F(92940250000,147)
assert F(cert['gaussian_barrier_N_per_m4_exact'])>0
assert F(cert['gaussian_uniform_deep_mass_fraction_upper_exact'])<F(3,10**11)
assert F(cert['gaussian_event_probability_lower_exact'])>F(9999,10000)
assert exp_lower(F(117,5),27)>F(10**11,9)
assert exp_lower(F(25,2),17)>240000
assert F(cert['agmon_gamma_check_margin_N_per_m4_exact'])>0
print('R6 exact-rational continuum and Gaussian tests: PASS (all 7 assertions)')
