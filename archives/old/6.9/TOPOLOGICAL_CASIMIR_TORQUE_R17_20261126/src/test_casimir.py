#!/usr/bin/env python3
"""Unit and cross-interface tests for the R1 numerical paper."""
import sys, math, json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from casimir_torque_numeric import *
from full_volume_born import full_volume_torque
from certified_ribbon import bound_ribbon

def close(a,b,rel=2e-10):
    assert abs(a-b) <= rel*max(abs(a),abs(b),1e-100), (a,b,rel)

def main():
    # Shape volume and tensor integral from samples.
    n=ribbon_nodes(64,12,64,m=1)
    X,Y,Z,ny,nz,nx,w=n
    close(float(np.sum(w)),V_a,2e-13)
    moment=np.array([[np.dot(w,nx*nx),np.dot(w,nx*ny),np.dot(w,nx*nz)],
                     [np.dot(w,nx*ny),np.dot(w,ny*ny),np.dot(w,ny*nz)],
                     [np.dot(w,nx*nz),np.dot(w,ny*nz),np.dot(w,nz*nz)]])/V_a
    close(moment[0,0],.25,1e-11);close(moment[1,1],.25,1e-11)
    close(moment[2,2],.5,1e-11);close(moment[1,2],.25,1e-11)
    # Anisotropy handedness and full 6D nonzero Born coefficient.
    for d in (2.,4.,6.):
        p=dipole_born_thermal(d*1e-6,300.)
        mp_val=dipole_born_thermal_mp(d*1e-6,300.)
        close(p[0],mp_val,2e-14)
        assert p[1]<p[0]*1e-16
        full_plus,*_=full_volume_torque(d,na=(48,6,16),nb=(4,6,12),N=24,m=1)
        full_minus,*_=full_volume_torque(d,na=(48,6,16),nb=(4,6,12),N=24,m=-1)
        close(full_plus,-full_minus,1e-12)
        assert full_plus>0
        bnd=bound_ribbon(d,300.,{2.:32,4.:20,6.:16}[d])
        assert bnd['quadrature_Cauchy_bound_Nm']>0
        print('PASS',d,'um', 'full_plus',full_plus,'full_minus',full_minus,'point',p[0], 'Cauchy bound',bnd['quadrature_Cauchy_bound_Nm'])
    # In the fixed-T, large-d limit the point-polarizability expression must reduce to n=0 term.
    d=40e-6;T=300
    classical=KB*T*beta_a*beta_b/(4*d**6)
    close(dipole_born_thermal(d,T)[0],classical,1e-11)
    # closed-cycle work integral is identically zero by trig
    theta=np.linspace(0,2*np.pi,10001)
    torque=np.sin(2*theta)+.5*np.cos(2*theta)
    assert abs(np.trapezoid(torque,theta))<1e-12
    print('ALL TESTS PASS')
if __name__=='__main__':main()
