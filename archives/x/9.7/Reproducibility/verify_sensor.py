import json, numpy as np
from pathlib import Path
from scipy.special import erfcinv
from scipy.constants import pi, proton_mass as mp, elementary_charge as e
root=Path(__file__).parent
# Finite 3D Laplace mode, both faces x=+-L driven antisymmetrically.
a=1e-6;R=20*a;s=a;L=30*a
kappa=pi/(np.sqrt(2)*L)
# Ramo-Shockley weighting function: x=-L boundary w=cos(pi y/2L)cos(pi z/2L);
# x=+L & four lateral boundaries w=0. This is a *graded* ideal sensing boundary.
delta_w=abs(np.sinh(kappa*s)/np.sinh(kappa*L))
# Equal Gaussian noise distributions at ±delta Q/2, optimal Bayesian threshold.
p_read=.001
snr_req=2*np.sqrt(2)*erfcinv(2*p_read)
sigmaQ_max=delta_w/snr_req
# Strict 6-syndrome readout-only failure union budget <=1% means per-readout <=0.01/6
p_read6=.01/6
snr_req6=2*np.sqrt(2)*erfcinv(2*p_read6)
sigmaQ_max6=delta_w/snr_req6
# Three phase Laplace polynomial trap; assess unconfined global-extension crosstalk.
q=.20;rf=1e9;om=2*pi*rf;r0=.1*a
Vref=q*mp*om**2*r0**2/(2*e)
# at lab point (R,0,0), r0=0.1a, f1=(x^3-3s^2 x)/(6s)
fx=(R**3-3*s*s*R)/(6*s)
Ex_grad=(R*R-s*s)/(2*s)
Voutside=Vref*fx/r0**2
Eoutside=Vref*Ex_grad/r0**2
# compact central cube ±2.5a; bound 3 field polynomials with sampled boundary/time.
points=np.linspace(-2.5*a,2.5*a,33)
maxV=0
for x in points:
  for y in points:
    for z in [-2.5*a,2.5*a]:
      f1=(x**3-3*x*y**2-3*s*s*x)/(6*s)
      f2=(z*(x*x-s*s)-z**3/3)/(2*s)
      f3=x*y*z/s
      # conservative triangle bound over time; phase correlations could make smaller
      maxV=max(maxV,Vref*(abs(f1)+abs(f2)+abs(f3))/r0**2)
# Also x faces, y faces
for x in [-2.5*a,2.5*a]:
  for y in points:
    for z in points:
      f1=(x**3-3*x*y**2-3*s*s*x)/(6*s)
      f2=(z*(x*x-s*s)-z**3/3)/(2*s)
      f3=x*y*z/s
      maxV=max(maxV,Vref*(abs(f1)+abs(f2)+abs(f3))/r0**2)
for y in [-2.5*a,2.5*a]:
  for x in points:
    for z in points:
      f1=(x**3-3*x*y**2-3*s*s*x)/(6*s)
      f2=(z*(x*x-s*s)-z**3/3)/(2*s)
      f3=x*y*z/s
      maxV=max(maxV,Vref*(abs(f1)+abs(f2)+abs(f3))/r0**2)
result={
 'sensor_weighting':{'finite_box_L_m':L,'ancilla_center_s_m':s,
  'weighting_potential_delta_dimensionless':delta_w,
  'induced_charge_contrast_elementary_charge_units':delta_w,
  'threshold_readout_error':p_read,'required_charge_separation_over_sigma':snr_req,
  'maximum_rms_charge_sensor_noise_e_per_shot':sigmaQ_max,
  'budget_per_readout_for_total_1pct':p_read6,
  'required_snr_for_total_1pct_readout_only':snr_req6,
  'max_rms_noise_e_per_shot_total_1pct_readout_only':sigmaQ_max6,
  'limitations':'Noise is Gaussian equal-variance and independent per shot; geometry uses ideal graded electrostatic weighting potential, does not certify hardware sensor.'},
 'RF_3phase_extension':{'qref':q,'Vrf_V':Vref,
   'at_electron_ring_R_over_a':20,'unshielded_cubic_phi_peak_component_V':Voutside,
   'unshielded_cubic_E_peak_component_V_per_m':Eoutside,
   'central_2p5a_cube_boundary_voltage_triangle_upper_V':maxV,
   'limitations':'RF harmonic multipole is a local expansion. The unshielded global polynomial would strongly perturb the outer electron torus. A screened finite-electrode boundary and joint Coulomb field remain to be solved.'}
}
(root/'sensor_verification.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
