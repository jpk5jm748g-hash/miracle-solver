#!/usr/bin/env python3
"""Interval certificate for R19's continuum filling and normal-RPA no-gap threshold.
At kBT = 0.025851999786435535 eV (declared numeric thermodynamic constant),
mu=0.03 eV and R15 band hoppings, the 32^3 interval occupation sum plus
complex-strip trapezoidal remainder is < 0.64. Therefore the exact chemical
potential at filling 0.64 exceeds 0.03 eV. The rest uses positive envelopes.
"""
from __future__ import annotations
from mpmath import iv
import json
from pathlib import Path

iv.dps=38
N=32
T=iv.mpf('0.025851999786435535')
mu0=iv.mpf('0.03')
g=iv.mpf('0.055');om=iv.mpf('0.112'); sigma=iv.mpf('0.85')
tx=iv.mpf('0.042');ty=iv.mpf('0.027');tz=iv.mpf('0.024')
c=[iv.cos(2*iv.pi*j/N) for j in range(N)]
S=iv.mpf(0)
for i in range(N):
 for j in range(N):
  for k in range(N):
   e=-2*(tx*c[i]+ty*c[j]+tz*c[k])
   S+=1/(1+iv.exp((e-mu0)/T))
occ=S/(N**3)
a=iv.mpf('0.2')
width=2*(tx+ty+tz)*(iv.exp(a)-iv.exp(-a))/2
pole=iv.pi*T/2
r=iv.exp(-a*N)
tr_err=((1+r)/(1-r))**3-1
upper_occ=occ+tr_err
# Rigorous interval Jacobi-theta enclosure for the Gaussian normalized sum.
def theta_enclosure(scale,J=12):
 z=iv.mpf(1)
 for n in range(1,J+1):
  z+=2*iv.exp(-scale*n*n)
 tail=2*iv.exp(-scale*(J+1)**2)/(1-iv.exp(-scale*(2*J+3)))
 return z, z+tail
z1lo,z1hi=theta_enclosure(1/(2*sigma**2))
z2lo,z2hi=theta_enclosure(1/(sigma**2))
s2lo=(z2lo/z1hi**2)**3
s2hi=(z2hi/z1lo**2)**3
chi=(1+1/((iv.exp(mu0/(2*T))+iv.exp(-mu0/(2*T)))/2)**2)/(4*T)
lam=g*g*s2hi/(2*om*T)
rho=2*g*g/om*chi
criterion=lam/(1-rho)

def strinterval(x):
 return {'lower':str(x.a),'upper':str(x.b)}
assert float(width.b) < float(pole.a)
assert float(upper_occ.b) < .64
assert float(rho.b) < 1
assert float(criterion.b) < .2
report={
    'scope':'Computer-assisted outward-rounded interval arithmetic for the declared decimal kBT and hopping inputs, exact continuum filling using analytic strip trapezoid error. Normal-RPA+fixed-normal-gap certificate only.',
    'kBT_eV':strinterval(T), 'strip_im_energy_bound_eV':strinterval(width),
    'strip_pole_limit_eV':strinterval(pole), 'occupation_N32_at_mu_0p03':strinterval(occ),
    'analytic_3D_trapezoid_error_bound':strinterval(tr_err),
    'certified_continuum_occupation_upper_mu_0p03':strinterval(upper_occ),
    'certified_mu_lower_eV':0.03, 'l2_Gaussian_inf_lower':strinterval(s2lo),
    'l2_Gaussian_inf_upper':strinterval(s2hi),
    'static_chi_bound_for_mu_at_least_0p03':strinterval(chi),
    'normal_RPA_feedback_upper':strinterval(rho),
    'normal_RPA_full_frequency_no_gap_bound':strinterval(criterion),
    'pass':'All upper bounds strictly below criteria; excludes nonzero gap in R19 normal-RPA-dressed Gor\u2019kov reduction for exact continuum filling 0.64, all Matsubara and continuum momenta.'}
BASE=Path(__file__).resolve().parent.parent
(BASE/'results/r19_interval_certificate.json').write_text(json.dumps(report,indent=2))
print('PASS R19 interval certification')
for k in ['occupation_N32_at_mu_0p03','analytic_3D_trapezoid_error_bound','certified_continuum_occupation_upper_mu_0p03','l2_Gaussian_inf_upper','static_chi_bound_for_mu_at_least_0p03','normal_RPA_feedback_upper','normal_RPA_full_frequency_no_gap_bound']:
 print(k,report[k])
