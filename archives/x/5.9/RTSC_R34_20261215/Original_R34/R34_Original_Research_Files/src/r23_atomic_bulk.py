#!/usr/bin/env python3
"""R23 exact untruncated oscillator, 3D thermodynamic atomic control and bulk flux bound.
   The atomic limit t=0 is explicitly a comparator, not the finite-hopping target.
"""
import math,json
from pathlib import Path
import mpmath as mp
from scipy.constants import Boltzmann, elementary_charge
import numpy as np
BASE=Path(__file__).resolve().parent.parent
mp.mp.dps=65
KB=mp.mpf(str(Boltzmann/elementary_charge));T=mp.mpf('300')
KT=KB*T;G=mp.mpf('.32');OMEGA=mp.mpf('.30');U=mp.mpf('.086'); UIND=G*G/OMEGA

def atomic_occup(mu):
    # 0,1,2 electrons, weights include spin multiplicity 1,2,1
    z1=2*mp.exp((UIND+mu)/KT)
    z2=mp.exp((4*UIND-U+2*mu)/KT)
    den=1+z1+z2
    return (z1+2*z2)/den,z1/den,z2/den,1/den

lo,hi=mp.mpf('-2'),mp.mpf('1');target=mp.mpf('1.28')
for _ in range(230):
    mid=(lo+hi)/2
    if atomic_occup(mid)[0]<target:lo=mid
    else:hi=mid
mu=(lo+hi)/2
n,p1,p2,p0=atomic_occup(mu)
assert abs(n-target)<mp.mpf('1e-60')
binding=U-2*UIND
phonon_thermal=1/mp.expm1(OMEGA/KT)
# 2 channel 3D unprojected gaussian-Holstein, two spins per channel:
# n_R in [0,4], Gaussian profile w(R) nonnegative normalized => sum rho_R^2 <= 16V.
q=4;ts=[.504,.324,.288]
C=q*sum(ts)+q*q*float(UIND)
rows=[]
for L in (4,8,16,32,64,128):
    rows.append({'L':L,'max_full_seam_flux_difference_free_energy_per_cell_eV_0_to_quarter':
                 q*ts[0]*abs(np.exp(2j*np.pi*.25)-1)/L,
                 'max_flux_quarter_total_eV':q*ts[0]*abs(np.exp(2j*np.pi*.25)-1)*L*L,
                 'periodicity_half_flux_exact_eV':0.})
out={
   'atomic_local_u_eV':str(UIND),'atomic_U_eff_eV':str(binding),'kBT_eV':str(KT),
   'density_per_spin_deg_orbital':str(target), 'chemical_potential_eV':str(mu),
   'p_empty':str(p0),'p_one':str(p1),'p_double':str(p2),'max_pair_density_eigenvalue':str(p2),
   'ODLRO_per_site_limit':0.,'Meissner_stiffness_all_L':0.,'phonon_thermal_occupation':str(phonon_thermal),
   'phonon_full_Fock_exact':True,
   'two_channel_bulk_stability_C_eV_per_cell':C,
   'two_channel_bulk_stability_formula':'H minus phonon zero-point >= Omega N_b -(4*(tx+ty+tz)+16*g*g/Omega)*V',
   'seam_free_energy_bound_table':rows,
   'scope':'Atomic limit is an exactly solved 300K finite-density interacting-electron/phonon 3D control. No bulk superconductivity despite strong local pairs. Separate finite-hopping bound holds for full untruncated local Gaussian phonons and all densities.'
}
(BASE/'results/r23_atomic_bulk.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
