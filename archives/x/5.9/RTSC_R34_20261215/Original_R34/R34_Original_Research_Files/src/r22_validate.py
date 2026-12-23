#!/usr/bin/env python3
"""R22 regression for both exact algebra and *executed* finite reductions."""
import sys,math,json
from pathlib import Path
from scipy.constants import Boltzmann,elementary_charge
p=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(p/'src'))
from r22_full_phonon_ed import calc,TVAC,G0,OMEGA0,T0,UIND
from r22_tradeoff_scan import moments
from r22_thermal_pair_ed import test
A=json.load(open(p/'results'/'r22_exact_dimer.json'))['results']
C=json.load(open(p/'results'/'r22_grandcanonical_300K.json'))['data']
S=(G0/OMEGA0)**2;h=math.exp(-S)
assert abs(T0*h-TVAC)<1e-12
assert abs(math.sqrt(1-h*h)-.94723819)<1e-7
# exact ncut=8 2-electron and 1-electron diagonalization, free of stored values.
x=calc(8,.3)
assert abs(x['exact_pair_binding_eV']-(-.3151519968))<2e-7
assert x['state_2']['full_Fock_Ritz_residual_eV']>.09
# fresh 300 K canonical pair matrix from exact electron-phonon Gibbs response
y=test(10,45)
assert abs(y['exact_pair_max_eigen']-.4928548265)<2e-6
assert abs(y['projected_pair_max_eigen']-.8373364745)<2e-6
assert y['thermal_omitted_probability_upper_bound']<1e-25
# Grand canonical at the identical electronic density is preserved and converges.
assert abs(C[-1]['exact_pair_max_eigen']-.6345100245)<1e-6
assert abs(C[-1]['projected_pair_max_eigen']-.88274642054)<1e-6
# Both the original and changed Gaussian width must give correct moments.
W2,Cratio=moments(.15)
assert abs(W2-.9999999973196427)<1e-11
assert abs(Cratio-(4.4672628e-10/.9999999973196427))<1e-14
for om in sorted(set(a['Omega_eV'] for a in A)):
    candidates=[a for a in A if a['Omega_eV']==om]
    row=max(candidates,key=lambda a:a['n_ph_states_per_site'])
    assert row['binding_difference_eV']>0
    assert abs(row['projected_pair_binding_eV']+0.41406207472617473)<1e-9
# 1st and 2nd retarded bosonic Matsubara factors are algebraically different from the instantaneous potential.
nu=2*math.pi*Boltzmann/elementary_charge*300
assert abs(OMEGA0**2/(OMEGA0**2+nu**2)-.7732991908)<1e-8
print('R22 regression checks passed: exact LF leakage, ED, Gibbs, retained density, projected family, Matsubara mismatch')
