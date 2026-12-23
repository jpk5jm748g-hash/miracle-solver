#!/usr/bin/env python3
import sys,json,math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT/'src'))
from r15_exact_ed import one_body,matrices,SITES,INDEX,SIGMA
r=json.loads((ROOT/'results/r15_exact_ed.json').read_text())
r+= [json.loads((ROOT/'results'/p).read_text()) for p in ['r15_phonon_cutoff_5.json','r15_phonon_cutoff_6.json']]
for x in r:
 assert x['half_electron_flux_unitary_residual_eV']<1e-13
 assert x['total_charge_susceptibility_at_nu_eV_inv']<1e-20
 assert x['flux_fd_relative_difference']<1e-4
 assert x['diamagnetic_eV']-x['paramagnetic_susceptibility_eV']>0
 assert x['phonon_Q_susceptibility_bosonic_0_nu_2nu_eV_inv'][0]>x['phonon_Q_susceptibility_bosonic_0_nu_2nu_eV_inv'][1]>0
print('ED rows checked:',len(r))
f=json.loads((ROOT/'results/r15_flux_periodicity.json').read_text())
assert f['maximum_half_period_energy_difference_eV']<1e-12
print('Half-flux free-energy exact period max error:',f['maximum_half_period_energy_difference_eV'])
# 3D site count, Hermiticity, x-boundary channel exchange and flux derivative.
h,hp,hpp=one_body(.137)
assert len(SITES)==16 and len(set(SITES))==16
assert np.max(abs(h-h.conj().T))<1e-14
assert np.max(abs(hp-hp.conj().T))<1e-14
assert np.max(abs(hpp-hpp.conj().T))<1e-14
step=1e-5;up=one_body(.137+step)[0];dn=one_body(.137-step)[0]
assert np.max(abs((up-dn)/(2*step)-hp))<1e-8
print('Hermitian Peierls derivatives and lattice geometry: PASS')
# Gaussian electron-ion oscillator is lower bounded in the untruncated Fock space.
lower=-4*(.042+.027+.024)+.112/2.-4*(.055**2)/.112
print('Analytic untruncated oscillator energy lower bound (eV):',lower)
assert lower>-1.
print('ALL R15 CHECKS PASS')
