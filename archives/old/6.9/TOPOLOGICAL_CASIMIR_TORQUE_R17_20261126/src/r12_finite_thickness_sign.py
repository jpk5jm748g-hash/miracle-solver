#!/usr/bin/env python3
"""R12: exact-rational certificate and independent static 3D volume quadrature.

The exact certificate relies on harmonic averaging over the sphere and an
operator-norm bound on the third/fourth Cartesian derivatives of 1/r.
Quadrature is ONLY a floating-point cross-check, not the proof.
All geometry length units below are micrometers.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import pi
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parents[1]
R, a, b, d = Q(1, 2), Q(3, 100), Q(3, 200), Q(2)
t = R/d
h = d-R-a
mu2 = (a*a+b*b)/4
M1 = 24/h**4
M2 = 204/h**5
error = mu2*(M1/R + (1+a/R)*M2/2)
# Upper (negative) bound for J(t): exact sin^2 average = 1/2.
J_upper = -(2-t-t*t)/(4*(1+t)**5)
centerline_upper = J_upper/d**3
finite_upper = centerline_upper + error
assert R>a>=b>0 and h>0
assert finite_upper == Q(-79118908514, 7944616378125)
assert finite_upper < Q(-199,20000)
assert finite_upper < 0
# Stronger uniform family: 0<a<=1/25 um, 0<b<=a/2.
a_max=Q(1,25); b_max=a_max/2
h_min=d-R-a_max
mu2_max=(a_max*a_max+b_max*b_max)/4
error_family=mu2_max*(24/(R*h_min**4)+(1+a_max/R)*102/h_min**5)
family_upper=centerline_upper+error_family
assert family_upper < Q(-369,100000)

def finite_integral(Ns, Np, Nr, m=1):
    """Computes I_AB/(V_A V_B) by exactly integrating out the B sphere."""
    s=(np.arange(Ns)+.5)*2*np.pi/Ns
    p=(np.arange(Np)+.5)*2*np.pi/Np
    zz,ww=leggauss(Nr)
    rr=(zz+1)/2; wr=ww/2
    S=s[:,None,None]; P=p[None,:,None]; q=rr[None,None,:]
    erx=np.cos(S);ery=np.sin(S)
    c=np.cos(m*S/2); sn=np.sin(m*S/2)
    u=float(a)*q*np.cos(P);v=float(b)*q*np.sin(P)
    rho=float(R)+u*c-v*sn
    z=u*sn+v*c
    dx=float(d)-rho*erx;dy=-rho*ery;dz=-z
    r=np.sqrt(dx*dx+dy*dy+dz*dz)
    nx=c*erx;ny=c*ery;nz=sn
    n_dot_r=nx*dx+ny*dy+nz*dz
    Ky=3*n_dot_r*dy/r**5-ny/r**3
    Kz=3*n_dot_r*dz/r**5-nz/r**3
    ff=Ky*nz+ny*Kz
    jac=rho
    weight=q*wr[None,None,:]
    val=float((ff*jac*weight).sum())*(2*pi/Ns)*(2*pi/Np)*float(a*b)/(2*pi*pi*float(R*a*b))
    volume=float((jac*weight).sum())*(2*pi/Ns)*(2*pi/Np)*float(a*b)/(2*pi*pi*float(R*a*b))
    return val,volume

outputs=[]
for Ns,Np,Nr in [(32,16,6),(64,24,8),(96,32,10),(192,48,12)]:
    plus,vol=finite_integral(Ns,Np,Nr,m=1)
    minus,_=finite_integral(Ns,Np,Nr,m=-1)
    assert plus<0 and minus>0 and abs(plus+minus)<2e-13
    assert abs(vol-1)<3e-13
    assert plus<float(finite_upper)
    outputs.append(dict(Ns=Ns,Npsi=Np,Nr=Nr,
                        normalized_IAB_plus_um_minus3=plus,
                        normalized_IAB_minus_um_minus3=minus,
                        volume_ratio=vol,
                        centerline_normalized_J=float(-.5248997101183317/8),
                        periodic_dimensionless_L3_d3_coeff=16*pi/3*(float(d)**3)*plus))

r = dict(theorem="strictly negative finite-thickness static Born L^-3 coefficient",
         geometry_um=dict(R=str(R), a=str(a),b=str(b),d=str(d)),
         rational_certificate=dict(h=str(h),mu2=str(mu2),
          M1=str(M1),M2=str(M2),
          centerline_upper=str(centerline_upper), error_upper=str(error),
          finite_upper=str(finite_upper),finite_upper_decimal=float(finite_upper),
          family_a_max_um=str(a_max),family_b_max_um=str(b_max),
          family_finite_upper=str(family_upper),family_finite_upper_decimal=float(family_upper),
          sign_test='finite_upper < -199/20000 < 0'),
         crosschecks=outputs,
         scope='static Born leading periodic coefficient only; no all-orders Q prime sign')
(ROOT/'results/r12_finite_thickness_sign.json').write_text(json.dumps(r,indent=2)+'\n')
print('EXACT RATIONAL SIGN: PASS')
print('UNIFORM FAMILY CERTIFICATE < -369/100000:',family_upper,float(family_upper))
print('centreline upper:',centerline_upper,float(centerline_upper),'um^-3')
print('finite thickness error <=',error,float(error),'um^-3')
print('finite body upper:',finite_upper,float(finite_upper),'um^-3')
for row in outputs:
    print('GRID',row)
print('REFLECTION SIGN AND VOLUME: PASS (FLOATING-POINT CHECK ONLY)')
