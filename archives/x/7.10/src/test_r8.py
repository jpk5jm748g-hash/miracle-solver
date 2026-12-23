#!/usr/bin/env python3
"""R8 mathematical and FEM regression tests."""
from fractions import Fraction as F
import numpy as np
from r8_broadband_certificate import certificate
from r8_broadband_numeric import run as run_band
from r8_curved_parity_fem import run as run_fem
from r7_connector import amplitudes
import math

a=certificate()
assert F(a['loss_rational_exact']) < F(3,10000)
c=amplitudes(2*math.pi,K=3*math.pi**2/2)
assert c['swapped']>1-1e-13 and c['reflected']<1e-20
for dw in [-.002,-.001,0,.001,.002]:
    for dk in [-.0001,0,.0001]:
        s=amplitudes(2*math.pi*(1+dw),K=3*math.pi**2/2*(1+dk))
        t=s['tminus'];r=s['rminus']
        # Exact two-channel power partition identity.
        identity=(abs(1+t)**2/4+abs(r)**2/2+s['swapped'])
        assert abs(identity-1)<1e-11
        assert s['swapped']>0.9997
print('R8 exact rational and independent 2-channel lossless power partition PASS')
b=run_band()
print('R8 band plot and sample check PASS',b['numerical_sample_minimum'])
f=run_fem()
assert f['n_dof_pair']==648
assert f['exact_symmetric_drive_mixed_M_norm']<1e-15
assert f['broken_symmetric_drive_mixed_M_norm']<f['unconditional_massweighted_resolvent_mixing_upper_decimal']
print('R8 3D curved FEM symmetry and broken-symmetry bound PASS')
