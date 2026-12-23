#!/usr/bin/env python3
"""R4 independent regression & local model-interface checks."""
from r4_continuum_ports import exact_3d_axial,fem_run
from r4_rational_interval import run as rational
from math import isclose
import numpy as np

def test():
    # exact analytic continuum flux balance at various frequencies / damping
    for w in (0.4,0.75,1.,1.5,2.2):
        for loss in (0., 0.001,0.02,0.05,0.2):
            r=exact_3d_axial(w,loss)
            assert 0<=r['R']<1
            assert 0<r['T']<=1+1e-12
            assert r['A']>=-1e-13
            assert r['energy_balance_residual']<3e-11
            if loss==0:
                assert abs(r['T']-1)<1e-12 and r['R']<1e-24
            else:
                assert r['A']>0 and r['T']<1
    # P1 FEM passivity identity and numerical refinement towards exact 3D continuum.
    vals=[fem_run(nx,nc,0.05) for nx,nc in [(4,2),(8,2),(12,3)]]
    assert vals[0]['T_error']>vals[1]['T_error']>vals[2]['T_error']
    assert max(v['balance_residual'] for v in vals)<1e-11
    dark=[fem_run(nx,nc,0.05,True) for nx,nc in [(4,2),(8,2),(12,3)]]
    assert dark[0]['T_error']>dark[1]['T_error']>dark[2]['T_error']
    assert abs(exact_3d_axial(loss=0)['T']-1)<1e-15
    rational()
    print('PASS R4: exact 3D continuum power law, strict full loss, 3D FEM balance/refinement, dark channel, rational certificate')
if __name__=='__main__':test()
