#!/usr/bin/env python3
"""V5: gauge-complete finite-temperature optical Lorentz convolution,
finite-beta Kubo-Mori Laplace check, ordered high-T fixed-volume coefficient,
clean-ballistic trap, and a moment-indistinguishability certificate.

No finite-temperature Hubbard dc conductivity or Planckian rate is simulated.
"""
from __future__ import annotations
import contextlib
import io
import json
import runpy
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from numpy.polynomial.legendre import Legendre, leggauss

ROOT = Path(__file__).resolve().parent
with contextlib.redirect_stdout(io.StringIO()):
    base = runpy.run_path(str(ROOT / 'verify_transport.py'))

h = base['h']
j = base['j']
k = base['k']
V = base['N_SITE']
DIM = base['DIM']
t = float(base['T_HOP'])
en, u = eigh(h)
je = u.conj().T @ j @ u
ke = u.conj().T @ k @ u
delta = en[None,:] - en[:,None]
nonzero = np.abs(delta) > 1e-9
tracial = np.abs(je)**2 / (DIM * V)


def thermal_spectrum(beta):
    p = np.exp(-beta*(en-en.min()))
    p /= np.sum(p)
    out = np.zeros_like(delta)
    # symmetric logarithmic means (p_n-p_m)/(beta*(E_m-E_n))
    # finite differences stable via expm1 for small beta
    nz = nonzero
    out[~nz] = np.broadcast_to(p[:, None],delta.shape)[~nz]
    out[nz] = (p[:,None] * (-np.expm1(-beta*delta)) / (beta*np.where(nz,delta,1)))[nz]
    weights = out * np.abs(je)**2 / V
    C0 = float(weights.sum())
    Cinf = float(weights[~nz].sum())
    kval = float(np.sum(p * np.real(np.diag(ke))) / V)
    D = kval - beta*(C0-Cinf)
    second = float(np.sum(weights*delta**2))
    return weights,C0,Cinf,kval,D,second


def check(beta, eta):
    w,C0,Cinf,kval,D,second = thermal_spectrum(beta)
    kernel = eta/(eta**2+delta**2)
    # signed physical full optical measure, including all Drude atom
    full_kubo = float(beta*np.sum((w*kernel)[nonzero]) + D/eta)
    # nonnegative Kubo-Mori Laplace (not by itself full physical sigma)
    mori = float(beta*np.sum(w*kernel))
    contact = float((kval-beta*C0)/eta)
    alternative = float(kval/eta-(beta/eta)*np.sum(w*delta**2/(eta**2+delta**2)))
    gamma2sq = second/C0
    lower = beta*C0*eta/(eta**2+gamma2sq)+contact
    upper = kval/eta
    assert abs(full_kubo-(mori+contact)) < 5e-11
    assert abs(full_kubo-alternative) < 5e-11
    assert lower-1e-11 <= full_kubo <= upper+1e-11
    return {'beta':beta,'eta':eta,'k_over_V':kval,'C0':C0,
            'Cinf':Cinf,'drude_D':D,'full_signed_Kubo_signal':full_kubo,
            'nonnegative_Mori_signal':mori,'diamagnetic_contact':contact,
            'identity_residual':full_kubo-mori-contact,
            'altern_form_residual':full_kubo-alternative,
            'jensen_lower':lower,'jensen_upper':upper,
            'gamma2_squared':gamma2sq,
            'high_T_rescaled_S_over_beta':full_kubo/beta,
            'operational_Gamma_eta':(beta*C0/full_kubo) if full_kubo>0 else None}

eta = 0.9
results = [check(beta, eta) for beta in (1.3,0.2,0.04,0.008,0.001,0.00001)]
A_finite = float(np.sum(tracial*eta/(eta**2+delta**2)))
assert abs(results[-1]['high_T_rescaled_S_over_beta']-A_finite) < 1e-3
# direct high-T tracial current susceptibility = t^2 at all finite L
assert abs(float(np.sum(tracial))-t*t) < 1e-12
Gamma_fin = float(t*t/A_finite)
assert abs(results[-1]['operational_Gamma_eta']-Gamma_fin) < 1e-3

# Clean periodic spin-exchange lattice, g=U=v=0: h0=-K and [h0,J]=0.
h_clean = -k
comm_clean = h_clean@j-j@h_clean
clean_comm_norm = float(np.linalg.norm(comm_clean,ord=np.inf))
assert clean_comm_norm < 1e-12
clean_m0 = float(np.trace(j@j).real/(DIM*V))
assert abs(clean_m0-t*t)<1e-12
clean_A = clean_m0/eta
assert abs(clean_A-t*t/eta)<1e-12

# Mathematically positive normalized even spectral densities with identical
# m_0, m_2 and m_4, but different omega=0 densities / Abel limits.
p6 = Legendre.basis(6)
xg,wg = leggauss(32)
epsilons = (-0.8,0.0,0.8)
moment_data = []
for eps in epsilons:
    y = 0.5*(1+eps*p6(xg))
    ms = [float(np.dot(wg, (xg**power)*y)) for power in (0,2,4)]
    assert np.allclose(ms,[1.,1./3.,1./5.],atol=5e-14)
    def dens(x):
        return .5*(1+eps*p6(x))
    f_zero = dens(0.)
    assert f_zero>0
    abel = []
    for e in (0.5,0.1,0.02,0.003):
        # use quadrature adapted to the narrow Poisson peak
        val,err = quad(lambda z: e*dens(z)/(e*e+z*z),-1,1,
                       points=[0.0],epsabs=1e-11,epsrel=1e-11,limit=500)
        abel.append({'eta':e,'A_eta':float(val),'pi_times_f_at_zero':float(np.pi*f_zero),
                     'error':float(val-np.pi*f_zero)})
    assert abs(abel[-1]['error']) < 0.04
    moment_data.append({'epsilon':eps,'m0_m2_m4':ms,'density_at_zero':float(f_zero),
                        'Abelian_dc_limit':float(np.pi*f_zero), 'broadening':abel})

out = {
  'scope':'64-state twisted interacting Hubbard; full optical signed Drude retained',
  'matrix_dimension':DIM, 'sites':V,'eta':eta,
  'finite_temperature_gauge_identity':results,
  'highT_exact_finite_L_coefficient':A_finite,
  'highT_exact_finite_L_operational_Gamma':Gamma_fin,
  'clean_ballistic':{'clean_J_conserved_infinity_norm':clean_comm_norm,
                     'tracial_m0':clean_m0,'A_eta':clean_A,
                     'linear_regulated_rho_slope':1/clean_A,
                     'genuine_dc':'ballistic/infinite (not finite Ohmic)'},
  'positive_legendre_spectra_moment_ambiguity':moment_data,
  'verified':'all identity, inequality, and spectral moment tests passed'
}
(ROOT/'verified_v5_results.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
