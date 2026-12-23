#!/usr/bin/env python3
"""Independent R7 regression tests for exact formulas, rational bounds, ring and FEM."""
import math
import numpy as np
from r7_connector import amplitudes,exact_profile,build_results as run_connector
from r7_rational_certificate import certify
from r7_ring import build_results as run_ring
from r7_3d_fem import run_one
from scipy.integrate import quad

def test_design():
    K=1.5*math.pi**2
    x=amplitudes(2*math.pi,K=K)
    assert np.max(np.abs(x['transmission']-np.array([[0,1],[1,0]])))<3e-14
    assert np.max(np.abs(x['reflection']))<3e-14
    for position in [0.,0.2,0.37,0.65,1.]:
        f1,f2=exact_profile(position)
        h=1e-6
        a,b=exact_profile(position-h),exact_profile(position+h)
        if 0<position<1:
            d2=np.array([(a[i]+b[i]-2*(f1,f2)[i])/(h*h) for i in range(2)])
            f=np.array([f1,f2]);M=np.array([[1.,-1.],[-1.,1.]])
            assert np.max(abs(d2+(2*math.pi)**2*f-K*M@f))<1e-3
    assert abs(exact_profile(0)[0]-1)<1e-14
    assert abs(exact_profile(1)[1]-1)<1e-14

def test_flux():
    K=1.5*math.pi**2
    for k_ratio in [0.8,1.,1.13,1.28]:
        for kr in [.8,1.,1.06]:
            x=amplitudes(2*math.pi*k_ratio,K=K*kr)
            assert x['unitary_defect']<1e-12
            assert x['flux_defect']<1e-12

def test_ring():
    x=run_ring()
    assert x['odd_monodromy_equals_I']
    assert x['even_monodromy_equals_minus_I']
    assert abs(x['exact_even_sector_spectral_distance']-(20/9)*math.pi**2)<1e-12

def main():
    test_design();print('R7 exact 3D axial displacement identity: PASS')
    test_flux();print('R7 open channel energy conservation: PASS')
    certificate=certify();print('R7 all Fraction proof bounds: PASS',certificate['swapped_power_strict_lower'])
    test_ring();print('R7 finite-ring monodromy / parity spectrum: PASS')
    for nx in [4,8,12]:
        out=run_one(nx=nx,nc=2)
        assert out['surface_flux_defect']<1e-10
    print('R7 independent full 3D tetra FEM residual/flux checks: PASS')

if __name__=='__main__':main()
