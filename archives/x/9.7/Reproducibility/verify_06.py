#!/usr/bin/env python3
"""R46: exact slab Green envelope, finite-annulus Bessel mode, Coulomb gate-time bound.
All calculations are for the explicitly stated *static Dirichlet* device;
not a full retarded Maxwell/solid-state/gate performance simulation.
"""
import json
from math import pi, exp, sqrt, asin
from pathlib import Path
import numpy as np
from scipy.special import k0, iv, kv
from scipy.constants import e, epsilon_0, hbar
import mpmath as mp

P=Path(__file__).resolve().parent
b, L, s, R, elec_a = 0.5,30.,1.,20.,1.
xi=0.01
Dmin=R-elec_a-(s+xi) # worst case, finite 0.01a wavepacket
eta=3.4121289011e-4

def slab_series(Z,D=Dmin,terms=200):
    x=pi*D/(2*Z)
    return (4./Z)*sum(float(k0((2*j+1)*x)) for j in range(terms) if (2*j+1)*x<700.)

def slab_packet_series(Z,D=Dmin,terms=200):
    x=pi*D/(2*Z)
    return (4./Z)*sum(float(k0(k*x)) for k in range(1,terms+1) if k*x<700.)

def slab_packet_elementary(Z,D=Dmin):
    x=pi*D/(2*Z)
    return (4./Z)*sqrt(pi/(2*x))*exp(-x)/(1.-exp(-x))

def slab_elementary(Z,D=Dmin):
    x=pi*D/(2*Z)
    return (4./Z)*sqrt(pi/(2*x))*exp(-x)/(1.-exp(-2*x))

def truncation_tail(Z,D=Dmin,N=2):
    # tail j=N,N+1,..., from K0(t) <= sqrt(pi/(2t))*exp(-t)
    x=pi*D/(2*Z)
    return (4./Z)*sqrt(pi/(2*(2*N+1)*x))*exp(-(2*N+1)*x)/(1.-exp(-2*x))

def annulus_radial(m,k,Z,ro=R,rs=s):
    kap=k*pi/(2*Z)
    U=iv(m,kap*rs)*kv(m,kap*b)-kv(m,kap*rs)*iv(m,kap*b)
    V=iv(m,kap*L)*kv(m,kap*ro)-kv(m,kap*L)*iv(m,kap*ro)
    DD=iv(m,kap*L)*kv(m,kap*b)-kv(m,kap*L)*iv(m,kap*b)
    result=U*V/DD
    assert np.isfinite(result) and result>0, (m,k,Z,result)
    return float(result)

def point_delta(Z, mmax=11, kmax=11):
    # point sources at (+/-s,0,0), electron at (R,0,0) (a=1 unit).
    return (8./Z)*sum(annulus_radial(m,k,Z)
                         for m in range(1,mmax+1,2) for k in range(1,kmax+1,2))

# Independent 60-digit modified-Bessel evaluation of the leading radial Green coefficient.
mp.mp.dps=60
kappa=mp.pi/4
Ump=mp.besseli(1,kappa*s)*mp.besselk(1,kappa*b)-mp.besselk(1,kappa*s)*mp.besseli(1,kappa*b)
Vmp=mp.besseli(1,kappa*L)*mp.besselk(1,kappa*R)-mp.besselk(1,kappa*L)*mp.besseli(1,kappa*R)
Dmp=mp.besseli(1,kappa*L)*mp.besselk(1,kappa*b)-mp.besselk(1,kappa*L)*mp.besseli(1,kappa*b)
first_hp=float((mp.mpf(8)/2)*Ump*Vmp/Dmp)
first_dp=(8./2)*annulus_radial(1,1,2)
assert abs(first_hp/first_dp-1)<5e-14

# The analytic slab envelope and high-precision Bessel sum must agree within the elementary bound.
Zs=[2.,3.,4.,6.,8.,10.,16.]
rows=[]
Ec=e*e/(4*pi*epsilon_0*1e-6) # a=1 micrometre
for Z in Zs:
    exact=slab_series(Z)
    upper=slab_elementary(Z)
    assert 0<exact<=upper
    packet=slab_packet_series(Z)
    packet_upper=slab_packet_elementary(Z)
    assert exact<packet<=packet_upper
    tmin=(sqrt(2)-2*eta)*hbar/(Ec*packet_upper)
    sphere_phase=pi/2-2*asin(sqrt(2*eta))
    tsphere=sphere_phase*hbar/(Ec*packet_upper)
    assert tsphere>tmin
    rows.append({'Z_over_a':Z,'x':pi*Dmin/(2*Z),
      'slab_exact_series_upper_dimensionless':exact,
      'elementary_closed_form_upper_dimensionless':upper,
      'general_packet_slab_series_upper_dimensionless':packet,
      'general_packet_elementary_upper_dimensionless':packet_upper,
      'controlled_X_gate_time_lower_s':tmin,
      'controlled_X_gate_sphere_geodesic_lower_s':tsphere,
      'cylinder_point_green_contrast_dimensionless':point_delta(Z),
      'partial_mode_m1k1_lower_dimensionless':8./Z*annulus_radial(1,1,Z)})
    assert rows[-1]['cylinder_point_green_contrast_dimensionless'] >= rows[-1]['partial_mode_m1k1_lower_dimensionless']
    # point charges are within the compact packets' support domain; all point contrasts obey stronger slab envelope
    assert rows[-1]['cylinder_point_green_contrast_dimensionless'] < upper

# Explicit far-field dominance in an exactly identical finite Dirichlet cylinder.
point=point_delta(2,11,11)
point_m3=point_delta(2,3,3)
point_m7=point_delta(2,7,5)
assert abs(point-point_m7)<2e-13
assert (point-point_m3)>0
assert truncation_tail(2,N=1)<2e-18

# Independent Green point sanity: free-space two-source contrast at the same observation point.
free_point=1./(R-s)-1./(R+s)
screening_ratio=free_point/point
assert screening_ratio>1e4

report={
 'model':'R45 annular cylinder b/a=0.5, L/a=30; symmetric Dirichlet plates z=+-Z; electron R/a=20 radius a; point +/− sources at radius a; normalized packet supports within radius 0.01a',
 'mathematical_assertion':'Exact Laplace Green-function envelope, not a QED or lossy Maxwell bound',
 'electron_source_transverse_distance_D_over_a':Dmin,
 'elementary_bound_at_Z_over_a_2_for_midplane_source':slab_elementary(2.),
 'elementary_bound_at_Z_over_a_2_for_all_packet_support':slab_packet_elementary(2.),
 'bessel_slab_series_at_Z_over_a_2_for_midplane_source':slab_series(2.),
 'bessel_slab_series_at_Z_over_a_2_for_packet':slab_packet_series(2.),
 'slab_tail_j_ge_1_at_Z_over_a_2':truncation_tail(2.,N=1),
 'cylinder_point_contrast_at_Z_over_a_2':point,
 'm1k1_exact_radial_first_mode_at_Z_over_a_2':first_hp,
 'm1k1_double_vs_60digit_relative_error':abs(first_hp/first_dp-1),
 'cylinder_point_sum_m3k3':point_m3,
 'cylinder_point_sum_m7k5':point_m7,
 'free_space_point_contrast_same_positions':free_point,
 'free_space_to_cylinder_point_contrast_ratio':screening_ratio,
 'energy_scale_Ec_J_for_a_1um':Ec,
 'target_per_branch_retained_error_eta':eta,
 'proven_time_lower_bound_us_for_a_1um':rows[0]['controlled_X_gate_time_lower_s']*1e6,
 'stronger_sphere_geodesic_time_lower_us':rows[0]['controlled_X_gate_sphere_geodesic_lower_s']*1e6,
 'relative_unitary_state_vector_bound':2*sqrt(2*eta),
 'relative_unitary_sphere_phase_lower_rad':pi/2-2*asin(sqrt(2*eta)),
 'full_hardware_certified':False,
 'Z_variation':rows,
 'notes': 'Annular point sum is a converged illustrative series at the single interior point; first (m=1,k=1) term alone is a mathematically positive lower expression. Slab upper bound applies to any positive normalized proton densities in the stated supports and all normalized electron vectors. The full compact packet bound includes all vertical sine modes; the odd-mode series is exact only for point charges at z=0 or z-even packet densities. The CNOT-time result assumes branch-diagonal frozen proton control and common electron drives, so it does not restrict arbitrary independently controlled ancilla interactions.'
}
(P/'verification_08.json').write_text(json.dumps(report,ensure_ascii=False,indent=2))
print('PASS: slab/Coulomb/annular spectral + controlled gate bound')
print('Z=2 Cslab=',rows[0]['slab_exact_series_upper_dimensionless'])
print('Z=2 packet elementary C=',rows[0]['general_packet_elementary_upper_dimensionless'])
print('Z=2 lowest independent point mode=',first_hp)
print('Z=2 converged point=',point)
print('Z=2 coherent controlled-X chord bound lower us=',report['proven_time_lower_bound_us_for_a_1um'])
print('Z=2 sharper sphere geodesic lower us=',report['stronger_sphere_geodesic_time_lower_us'])
print('Free space / annulus suppression at point=',screening_ratio)
