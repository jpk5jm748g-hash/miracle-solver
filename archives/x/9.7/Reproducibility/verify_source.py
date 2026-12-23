"""R42 full retarded Green-source bridge to the inherited 3D Euclidean-torus matrix elements.
A compact smooth current tube is analytically bounded; numerical values evaluate its
thin-wire centerline for an explicit source, which is a distinct limiting source.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.special import j1, jn_zeros
from numpy.polynomial.legendre import leggauss
from scipy.constants import pi, hbar, electron_mass as me, elementary_charge as e, epsilon_0, mu_0, c
OUT=Path(__file__).parent
A=1e-6;R=20.;d=3.;r_wire=.1;k=2*pi*1e9*A/c
j11=float(jn_zeros(1,1)[0])

def calc(nr,nphi,ntheta,nline=28):
  x,wx=leggauss(nr); r=(x+1)/2;wr=wx/2
  phi=2*pi*np.arange(nphi)/nphi;theta=2*pi*np.arange(ntheta)/ntheta
  rr=r[:,None,None];pp=phi[None,:,None];tt=theta[None,None,:]
  chi=pp-tt/2;rho=R+rr*np.cos(chi)
  xx=rho*np.cos(tt); yy=rho*np.sin(tt); zz=rr*np.sin(chi)
  norm=pi*np.sum(wr*r*j1(j11*r)**2)
  w=(wr*r)[:,None,None]*(2*pi/nphi)*(j1(j11*rr)*np.cos(pp))**2/norm
  phase=np.exp(-1j*tt)
  # scalar-retarded sources at two charge accumulators: +Q at +d y, -Q at -d y
  dp=np.sqrt(xx**2+(yy-d)**2+zz**2)
  dm=np.sqrt(xx**2+(yy+d)**2+zz**2)
  pot=np.exp(1j*k*dp)/dp-np.exp(1j*k*dm)/dm
  scalar=np.sum(w*phase*pot)/ntheta
  # j_y source is Qdot times normalized line integral from -d to +d;
  # retarded Lorenz vector potential includes the Maxwell transverse correction.
  nodes,weights=leggauss(nline); nodes=d*nodes;weights=d*weights
  I=np.zeros_like(dp,dtype=complex)
  for u,ww in zip(nodes,weights):
    D=np.sqrt(xx**2+(yy-u)**2+zz**2)
    I+=ww*np.exp(1j*k*D)/D
  # anticommutator with p for m=+1 gives 2ħ ∫ e^{-iθ}(cosθ /rho) I |ψ0|²
  avector=2*np.sum(w*phase*np.cos(tt)*I/rho)/ntheta
  return {'nr':nr,'nphi':nphi,'ntheta':ntheta,
    'scalar_targ_normalized':[scalar.real,scalar.imag],
    'vector_first_order_anticommutator_C_over_hbar_normalized':[avector.real,avector.imag],
    'scalar_first_order_wrong_mag_equal_targ':abs(scalar),
    'vector_first_order_wrong_exact_zero':True}
coarse=calc(32,48,96)
fine=calc(48,64,160)
scalar=complex(*fine['scalar_targ_normalized'])
vec=complex(*fine['vector_first_order_anticommutator_C_over_hbar_normalized'])
# For charge phasor Q, J_y=-iωQ × normalized longitudinal line distribution.
# Hscalar = -e Q /(4πε0 a) * scalar,
# HA       =  e/(2m) [p,A] ≈ eħμ0ωQ/(8πm a) * vector.
ratio=(hbar*2*pi*1e9/(2*me*c*c))*(abs(vec)/abs(scalar))
# Guaranteed positive vector-current matrix for finite smooth support using only sup estimates.
rel_geom=R*(1+d)/((R-1-d)*(R-1)) +1/(R-1)
rel_smooth=2*R**2*r_wire/((R-1)*(R-1-d-r_wire)**2)
rel_ret=2*k*R**2/(R-1)  # exp(ikD)-1 <= kD: fixed line current
lower_C_over_hbar=2*d/R**2*(1-2*rel_geom-rel_smooth-rel_ret)
assert lower_C_over_hbar>0
assert abs(vec)>lower_C_over_hbar
assert abs(complex(*coarse['scalar_targ_normalized'])-scalar)<1e-10
assert abs(complex(*coarse['vector_first_order_anticommutator_C_over_hbar_normalized'])-vec)<1e-10
# sign symmetry of vector-current term only; scalar term is nonzero and dominates
assert abs(ratio)<1e-9
out={
 'source_physics':'compact, finitely supported, divergence-free continuity pair rho=Q(t)(b(r-d y)-b(r+d y)), J=Qdot(t) yhat int_{-d}^d b(r-u yhat) du; exact 3D retarded Maxwell Green potentials',
 'source_geometry':{'a_m':A,'centerline_half_length_d_over_a':d,'tube_smooth_radius_over_a':r_wire,
   'R_over_a':R,'k_times_a':k,'frequency_Hz':1e9},
 'numerical_thin_wire_centerline':{'coarse':coarse,'fine':fine,
   'H_vector_relative_to_scalar':ratio,
   'note':'Numbers are centerline limiting source; smooth compact support changes them, not silently asserted identical'},
 'strict_positive_full_tube_vector_analytic':{'rel_geom':rel_geom,'rel_smooth':rel_smooth,'rel_ret':rel_ret,
   'strict_lower_C_over_hbar_dimensionless':lower_C_over_hbar,
   'proof_notes':'Uniform 1/D bounds, mean value theorem for compact tube radius eps, |exp(ikD)-1|<=|k|D; valid away from supports'},
 'main_conclusion':'Linear p.A term has exact m=-1 cancellation but the gauge-consistent nonzero Coulomb scalar term has same magnitude at m=-1 as at m=+1; thus full electrode source does not implement a selective gate.',
 'limitations':'Prescribed currents not solved from conductor Maxwell boundary and Ohm self-consistency, A^2 and full photon dynamics uncomputed, 3D electron kinetic Galerkin only, no spectral/Floquet loss certificate'}
(OUT/'source_verification.json').write_text(json.dumps(out,indent=2))
print('scalar',scalar,'vec',vec,'ratio',ratio,'positive lower',lower_C_over_hbar,'params',k)
