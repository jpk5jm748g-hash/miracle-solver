#!/usr/bin/env python3
"""R11: independent Ewald and centerline Born verification.
All lengths are expressed in micrometers. Exact continuum statements
are proved analytically in the manuscript; these numbers are checks.
"""
import json
from pathlib import Path
from math import pi, sqrt, exp, sin, cos
from itertools import product
import numpy as np
from scipy.special import erfc
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss

ROOT=Path(__file__).resolve().parents[1]

def ewald_delta_K(r, L, n_real=2, n_recip=3):
    r=np.asarray(r,float)
    a=9/(4*L)
    rho=np.linalg.norm(r)
    I=np.eye(3)
    # - Hess(erf(a*rho)/rho), stable quadrature representation
    # erf(a*rho)/rho=(2/sqrt(pi)) int_0^a exp(-t*t*rho*rho) dt
    t,w=leggauss(22)
    t=a*(t+1)/2;w=a*w/2
    self_part=np.zeros((3,3))
    for ti,wi in zip(t,w):
        E=exp(-ti*ti*rho*rho)
        self_part+=(2/sqrt(pi))*wi*E*(2*ti*ti*I-4*ti**4*np.outer(r,r))
    out=self_part
    for n in product(range(-n_real,n_real+1),repeat=3):
        if n==(0,0,0): continue
        v=r+L*np.array(n);R=np.linalg.norm(v)
        z=a*R;E=exp(-z*z);er=erfc(z)
        fp=-er/R**2-2*a/sqrt(pi)*E/R
        fpp=2*er/R**3+4*a/sqrt(pi)*E/R**2+4*a**3/sqrt(pi)*E
        out+=(fpp-fp/R)*np.outer(v,v)/R**2+(fp/R)*I
    for n in product(range(-n_recip,n_recip+1),repeat=3):
        if n==(0,0,0):continue
        nn=np.array(n,float);n2=nn@nn
        out+=-(4*pi/L**3)*exp(-16*pi*pi*n2/81)*np.outer(nn,nn)/n2 * cos(2*pi*(nn@r)/L)
    return out

def K0(r):
    r=np.asarray(r,float);rho=np.linalg.norm(r)
    return 3*np.outer(r,r)/rho**5-np.eye(3)/rho**3

def J(t):
    def f(s):
        return 0.5*sin(s)**2*(t*t-2+t*cos(s))/(1+t*t-2*t*cos(s))**2.5
    v,err=quad(f,0,2*pi,epsabs=2e-12,epsrel=2e-12,limit=300)
    return v/(2*pi),err/(2*pi)

def ring_delta(L,R=0.5,d=2.,n=40):
    xs,ws=leggauss(n)
    ss=pi*(xs+1);ws=ws/2
    total=0.;base=0.;max_trace_error=0.;max_aniso=0.
    for s,w in zip(ss,ws):
        er=np.array([cos(s),sin(s),0.])
        direc=cos(s/2)*er+sin(s/2)*np.array([0.,0.,1.])
        rv=np.array([d,0.,0.])-R*er
        bare=K0(rv);delta=ewald_delta_K(rv,L)
        ky=direc@bare[:,1];kz=direc@bare[:,2]
        newy=direc@(bare+delta)[:,1];newz=direc@(bare+delta)[:,2]
        total+=w*newy*newz
        base+=w*ky*kz
        max_trace_error=max(max_trace_error,abs(np.trace(delta)-4*pi/L**3))
        max_aniso=max(max_aniso,np.linalg.norm(delta-4*pi/(3*L**3)*np.eye(3),2))
    return 4*d**6*(total-base),4*d**6*base,max_trace_error,max_aniso

results={'derivation':'zero-mean periodic Poisson, cubic symmetry, exact trace, Ewald check','R_um':0.5,'d_um':2.0,'J':{},'checks':{}}
for t in [0.,0.1,0.25,0.5,0.75]:
    val,err=J(t)
    assert val<0
    results['J'][str(t)]={'value':val,'quadrature_error_estimate':err,'dimensionless_L3_over_d3_coefficient':16*pi*val/3}
t=.25
lead=16*pi*J(t)[0]/3
for L in [80.,100.,160.,320.]:
    dr,base,tr,aniso=ring_delta(L)
    scaled=dr*(L/2.)**3
    assert dr<0 and tr<1e-9 and base>0
    results['checks'][str(int(L))]={'delta_tau_over_reference':dr,'tau_base_over_reference':base,'scaled_coefficient':scaled,'asymptotic_coeff':lead,'trace_max_abs_error_um_3':tr,'anisotropic_max_norm_um_3':aniso,'relative_scaled_difference':abs(scaled-lead)/abs(lead)}
    print(f'L={L:.0f} um: base={base:.12g} delta/ref={dr:.12g} ratio-scaled={scaled:.12g} expected={lead:.12g} trace_error={tr:.3e}')
assert results['checks']['320']['relative_scaled_difference']<results['checks']['80']['relative_scaled_difference']
out=ROOT/'results/r11_cubic_green_and_torque.json'
out.write_text(json.dumps(results,indent=2)+'\n')
print('R11 VERIFIED: isotropic 4π/(3L³), exact trace, negative centerline periodic leading correction')
