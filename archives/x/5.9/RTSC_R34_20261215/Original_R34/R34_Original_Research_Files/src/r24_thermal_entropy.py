#!/usr/bin/env python3
"""Compute the exact-Gibbs-state boson-mean entropy bound derived using
Gibbs variational principle; deliberately distinguish P rho P from Gibbs(PHP)."""
from pathlib import Path
import json, math
from scipy.constants import Boltzmann, elementary_charge
from scipy.optimize import brentq
BASE=Path(__file__).resolve().parent.parent
V=8;D_e=16*16;omega=.3; a=2*.32;T=300
kBT=Boltzmann*T/elementary_charge
fref=V*kBT*math.log1p(-math.exp(-omega/kBT))
def gb(n):
 if n==0:return 0.
 x=n/V
 return (1+x)*math.log1p(x)-x*math.log(x)
def f(n):
 return omega*n-2*a*math.sqrt(n)-kBT*(math.log(D_e)+V*gb(n))-fref
root=brentq(f,20,25,xtol=1e-12)
res={'T_K':T,'sites':V,'electron_space_dim_fixed_1up_1down':D_e,'omega_eV':omega,
     'a_norm_bound_eV':a,'electron_fock_sector_N':2,'kBT_eV':kBT,
     'max_allowed_mean_phonon_N':root,'f_at_22_eV':f(22),'markov_tail_bound_for_M':[{'M':m,'bound':root/m} for m in [4,8,24,100,250,1000]],
     'scope':'True untruncated 300K Gibbs state moment bound for 2x2x2 R23 fixed-two-electron Hamiltonian. Weak expectation bound, NOT a certified thermal trace for Gibbs(PHP).'}
assert 21.9<root<22 and f(22)>0
(BASE/'results/r24_thermal_entropy.json').write_text(json.dumps(res,indent=2))
print('R24_300K_FULL_FOCK_ENTROPY_BOUND',root,'f(22)',f(22))
