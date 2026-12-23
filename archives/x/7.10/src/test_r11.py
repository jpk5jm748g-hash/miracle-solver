#!/usr/bin/env python3
"""Repeat R11 certification and basic exact thresholds independently."""
import sys
from fractions import Fraction as F
from math import factorial
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from r11_mobius_holonomy import run
r=run()
assert r['holonomy']==[[0,1],[1,0]]
assert r['gaussian_probability_certified_strictly_greater_than']=='9999/10000'
assert r['sample_odd_gap']>=r['gaussian_event_gap_lower']-1e-12
assert r['finite_time_modal_retention_lower']>=0.96
assert r['smooth_scalar_odd_ground_squared_frequency_lower']=='26/25'
assert 1.04<r['smooth_scalar_odd_ground_squared_frequency_upper_numeric']<1.064
assert r['heat_trace_positive_exact_rational_lower']==[int(F(4*12*3**12,500*factorial(12)).numerator), int(F(4*12*3**12,500*factorial(12)).denominator)]
import subprocess
subprocess.run([sys.executable,str(ROOT/'src'/'r11_scalar_torus_integral.py')],check=True,stdout=subprocess.DEVNULL)
print('R11 EXACT/NUMERICAL MODEL TESTS PASS')
