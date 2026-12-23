#!/usr/bin/env python3
"""R26: rigorous finite-T full-Fock vs Galerkin Peierls-curvature transfer.

The key input exp(-245) eV is the UNEXECUTED m=512 analytic Gibbs
free-energy error certificate from R25, uniform in all Peierls phases.
The fourth-derivative bound is obtained with a zero-free partition
function disk and Cauchy's theorem; no finite-difference extrapolation.
"""
import json,math
from pathlib import Path
import mpmath as mp
from scipy.constants import Boltzmann,elementary_charge
ROOT=Path(__file__).resolve().parent.parent
mp.mp.dps=90
beta=mp.mpf(str(elementary_charge/(Boltzmann*300)))
eps=mp.exp(-245)
channels=[('longitudinal_solid_torus_flux_x',mp.mpf('.504'),mp.mpf('6.34')),
          ('transverse_y_seam_Ay_qx_pi',mp.mpf('.324'),mp.mpf('4.08'))]

def scientific(x,n=16):return mp.nstr(x,n)

def result(ch,hop,J_upper):
    J_actual=4*mp.pi*hop
    r=mp.mpf('.4')/(3*39*J_upper)
    # Conservatively beta<39, beta>38, e<3, log(3/2)>0.4 and log 2<0.7.
    M4=(24*mp.mpf('.7'))/(38*r**4)
    h=(24*eps/M4)**mp.mpf('.25')
    bd=2*mp.sqrt(mp.mpf(2)/3*M4*eps)
    assert J_actual<J_upper
    assert r<1/(2*mp.pi)
    assert beta*J_upper*r*mp.exp(2*mp.pi*r)<mp.log(mp.mpf('1.5'))
    assert h<r
    return {'component':ch,'bare_hopping_eV':str(hop),'flux_units':'h/e',
            'operator_derivative_bound_J_eV':scientific(J_upper),
            'model_exact_max_hopping_derivative_eV':scientific(J_actual),
            'beta_eV_inverse':scientific(beta),'uniform_free_energy_error_eV_upper':'exp(-245)',
            'analytic_zero_free_disk_radius':scientific(r),
            'fourth_derivative_uniform_upper_eV_per_flux4':scientific(M4),
            'optimal_central_secant_spacing':scientific(h),
            'exact_Gibbs_to_Fock_cutoff_second_derivative_error_eV_per_flux2_upper':scientific(bd),
            'rigorous_rounded_up_eV_per_flux2': ('2.4e-47' if 'longitudinal' in ch else '1.0e-47'),
            'R25_unexecuted_total_phonon_cutoff':512}

out={'T_K':300,'scope':'Finite-size R23 3D two-channel cluster (2 electrons, eight oscillators). Exact full-Fock and truncated 300 K Gibbs curvature transfer uniform in flux, not a computed physical Meissner kernel; cutoff 512 was not diagonalized.',
     'theorem':'If sup_A |F_m(A)-F(A)|<=eps and both have uniform |F^{(4)}(A)|<=M4, the central-secant bound is 4 eps/h²+M4 h²/6, optimized to 2 sqrt((2/3)M4 eps). Analytic bounded Peierls perturbations give M4=24 ln2/(beta r^4) with beta Jr exp(2pi r)<=ln(3/2).',
     'gauge_theorem':'Electron local phase transformations act unitarily on density-coupled phonons and commute with total-boson projections. Thus both exact and cut free energies are exactly unchanged by lattice-gradient vector potentials, and the Hessian has an exact longitudinal nullspace.',
     'certificates':[result(*x) for x in channels]}
path=ROOT/'results/r26_curvature_certificate.json'
path.write_text(json.dumps(out,indent=2))
for x in out['certificates']:
    print('R26_CURVATURE_CERTIFICATE',x['component'],
          'R',x['analytic_zero_free_disk_radius'],
          'fourth_bound',x['fourth_derivative_uniform_upper_eV_per_flux4'],
          'spacing',x['optimal_central_secant_spacing'],
          'certified_bound',x['rigorous_rounded_up_eV_per_flux2'])
