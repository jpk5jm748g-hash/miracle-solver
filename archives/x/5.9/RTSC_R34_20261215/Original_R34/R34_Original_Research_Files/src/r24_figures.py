#!/usr/bin/env python3
"""Generate R24 figures from model-proved bounds and exact thermal Weyl trace."""
import json,math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.integrate import quad
from scipy.constants import Boltzmann,elementary_charge
BASE=Path(__file__).resolve().parent.parent
R=json.loads((BASE/'results/r24_fock_thermal.json').read_text())
Q=R['N_fock_Q_upper_for_2electron_sector'];Om=R['omega_eV'];s=R['s_thermal_displacement_norm_squared'];Delta=R['delta_eV'];

def pdfsave(name):
 plt.tight_layout();plt.savefig(BASE/'figures'/name,bbox_inches='tight');plt.close()

def main():
  M=np.arange(8,38)
  p=np.array([math.exp(m*math.log(Q)-math.lgamma(m+1)) for m in M])
  plt.figure(figsize=(6.4,3.7))
  plt.semilogy(M,p,label=r'rigorous upper $Q^M/M!$')
  plt.scatter([12,18,24,28],[p[M.tolist().index(i)] for i in (12,18,24,28)],s=15)
  plt.axhline(1.,linewidth=.8,linestyle='--',label='un-informative if bound exceeds 1')
  plt.xlabel('Total boson cutoff threshold M');plt.ylabel('Upper bound on ground-state P(N ≥ M)')
  plt.title('R24: untruncated Fock ground-state factorial-tail theorem')
  plt.grid(alpha=.22);plt.legend(fontsize=8);pdfsave('r24_fock_tail.pdf')
  
  m=np.arange(11,37)
  pp=np.array([math.exp(i*math.log(Q)-math.lgamma(i+1)) for i in m]);good=pp<1
  eb=Om*m[good]*pp[good]/(1-pp[good])
  plt.figure(figsize=(6.4,3.7));plt.semilogy(m[good],eb)
  plt.xlabel('Total boson cutoff threshold M');plt.ylabel('Energy-error upper bound (eV)')
  plt.title('R24: a priori full-Fock Galerkin ground-energy enclosure')
  plt.grid(alpha=.25);pdfsave('r24_energy_error.pdf')
  
  kBT=Boltzmann/elementary_charge
  temp=np.linspace(100,650,40)
  J0=R['J0_all_virtual_per_t2_eV_inv']
  ratios=[]
  for T in temp:
    beta=1/(kBT*T);n=1/math.expm1(beta*Om)
    fun=lambda t: math.exp(-Delta*t-s*((n+1)*(1+math.exp(-Om*t))+n*(1+math.exp(Om*t))))
    val=2*quad(fun,0,beta,epsabs=2e-13,epsrel=1e-11,limit=120)[0]
    ratios.append(val/J0)
  plt.figure(figsize=(6.4,3.7));plt.plot(temp,ratios)
  plt.axvline(300,linestyle='--',linewidth=.8)
  plt.scatter([300],[R['Jbeta_over_J0']],s=24)
  plt.xlabel('Temperature (K)');plt.ylabel(r'$J_\beta^{(2)}/J_0^{(2)}$')
  plt.title('R24: full-optical-phonon imaginary-time transfer kernel')
  plt.grid(alpha=.23);pdfsave('r24_thermal_transfer.pdf')
  print('R24_FIGURES_PASS', 'ratio300',R['Jbeta_over_J0'])
if __name__=='__main__':main()
