#!/usr/bin/env python3
"""R49 trap-jet-preserving sine-even harmonic control within same electrode RF channels.
Proves exact analytic harmonic symmetry and 0th/1st/2nd jets using SymPy;
computes electronic overlap for the inherited Bessel transverse profile.
A geometric available Dirichlet trace != physical realizability or CNOT fidelity.
"""
import json
import numpy as np
import sympy as sp
from scipy.special import jv,jn_zeros
from scipy.constants import e,hbar,electron_mass
from numpy.polynomial.legendre import leggauss
from pathlib import Path
P=Path(__file__).resolve().parent
x,y=sp.symbols('x y',real=True)
w=x+sp.I*y
F=w**(-2)-w**(-4)+sp.Rational(1,3)*w**(-6)
h=sp.im(sp.expand_complex(F)).simplify()
# Real and imaginary analytic functions harmonic.
assert sp.simplify(sp.diff(h,x,2)+sp.diff(h,y,2))==0
for xx in (1,-1):
 for a,b in [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]:
  assert sp.simplify(sp.diff(h,x,a,y,b).subs({x:xx,y:0}))==0,(a,b,xx)
assert sp.simplify(h.subs({x:-x,y:-y})-h)==0
alpha=jn_zeros(1,1)[0];norm=1/(np.pi*jv(2,alpha)**2)
rows=[]
for n in (20,40,80,160):
 xr,xw=leggauss(n)
 r=(xr+1)/2; weight=xw/2
 ph=2*np.pi*(np.arange(n*2)+.5)/(n*2)
 rho=20+r[:,None]*np.cos(ph)[None,:]
 den=norm*(r*jv(1,alpha*r)**2)*weight
 overlaps={str(m):float(2*np.pi*np.sum(den*np.mean(rho**(-m),axis=1))) for m in (2,4,6)}
 rows.append({'radial_nodes':n,'azimuthal_nodes':2*n,'overlaps':overlaps})
c2=rows[-1]['overlaps']['2']; c4=rows[-1]['overlaps']['4'];c6=rows[-1]['overlaps']['6']
omega=hbar/(electron_mass*(20e-6)**2)
beta_for_omega=2*hbar*omega/(e*c2)
# estimate precise bounded Taylor remainder for ion-support radius .01a
r=.01
# F'''(z)= -24z^-5+120z^-7-112z^-9; bound via |F'''(1)|+r sup |F''''|
# F''''=120 z^-6 -840z^-8 +1008 z^-10
F3at1=abs(-24+120-112)
F4max=120/(1-r)**6+840/(1-r)**8+1008/(1-r)**10
jetbound=(F3at1+r*F4max)*r**3/6
out={'analytic_potential':'Im[(1/w)^2 -(1/w)^4 + (1/3)(1/w)^6], w=(x+iy)/a',
  'laplace_zero_for_axis_excluded':True,'halfturn_even':True,'both_ion_sites_value_gradient_hessian_zero':True,
  'R_over_a':20,'Bessel_j11':float(alpha),
  'transverse_electron_overlap_convergence':rows,
  'sine_2_fourier_coefficient':c2,
  'sine_4_fourier_coefficient':-c4,
  'sine_6_fourier_coefficient':c6/3,
  'target_rate_rad_per_s':omega,
  'required_beta_V_for_sin2_transition_rate_omega':float(beta_for_omega),
  'beta_as_fraction_of_R45_0_412mV':float(beta_for_omega/0.0004121422412833584),
  'ion_packet_radius_over_a':r,
  'upper_bound_abs_h_on_ion_packet':float(jetbound),
  'upper_bound_beta_h_V_at_ion_packet':float(beta_for_omega*jetbound),
  'electron_physical_coupling_rate_from_overlap':'|beta| e c2/(2hbar)',
  'not_a_proof_of_broadband_port_realizability':True}
(P/'jet_control.json').write_text(json.dumps(out,indent=2))
print('OVERLAPS',rows[-1]['overlaps'],'BETA_V',beta_for_omega,'JET_BOUND',jetbound)
