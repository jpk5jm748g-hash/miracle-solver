#!/usr/bin/env python3
"""Untruncated 300 K Gaussian-Holstein Gibbs state in a 3D atomic (t=0)
finite-density lattice. This is an exactly soluble COMPARATOR, not the R21
finite-hopping superconducting target or evidence for a material.
"""
import math,itertools,json
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from scipy.constants import Boltzmann,elementary_charge
from r23_mobius_3d_cluster import CELLS,ORBS,IXCELL,W,G,OMEGA,U0,U1
ROOT=Path(__file__).resolve().parent.parent
KBT=Boltzmann*300/elementary_charge
M=len(ORBS)
# precompute a symmetric pair interaction: same-site Hubbard U0 for up-down,
# exponentially screened density repulsion U1 for any different electrons.
dist=np.zeros((M,M))
for i,(x,a) in enumerate(ORBS):
 for j,(y,b) in enumerate(ORBS):
  d=math.sqrt(sum(min(abs(x[k]-y[k]),2-abs(x[k]-y[k]))**2 for k in range(3)))
  dist[i,j]=d
Vrep=U1*np.exp(-dist)


def calc(n):
    states=list(itertools.combinations(range(M),n))
    energies=[];D=[];norms=[]
    for up in states:
      for dn in states:
        occ=list(up)+list(dn)
        energy=0.
        for a in range(len(occ)):
          for b in range(a+1,len(occ)):
            # R23-style U0 applied only to opposite spin same orbital
            energy+=Vrep[occ[a],occ[b]]
            if a<n and b>=n and occ[a]==occ[b]:energy+=U0
        rho=sum((W[IXCELL[ORBS[i][0]],:] for i in occ),np.zeros(len(CELLS)))
        energy-= G*G/OMEGA*float(np.dot(rho,rho))
        energies.append(energy)
        us=set(up);ds=set(dn)
        D.append([float((i in us) and (i in ds)) for i in range(M)])
        norms.append(float(np.dot(rho,rho)))
    E=np.array(energies);doubles=np.array(D)
    probs=np.exp(-(E-E.min())/KBT)
    probs/=probs.sum()
    localpair=probs@doubles
    mean_rho2=float(probs@np.array(norms))
    return {'N_up':n,'N_down':n,'electronic_configurations':len(E),
            'density_electrons_per_orbital':2*n/M,
            'onsite_pair_matrix_eigenvalue_max':float(localpair.max()),
            'onsite_pair_matrix_eigenvalue_over_orbitals':float(localpair.max()/M),
            'onsite_double_occupancy_sum':float(localpair.sum()),
            'mean_gaussian_density_square':mean_rho2,
            'flux_free_energy_secant_eV':0.,
            'exact_meissner_kernel_atomic_limit':0.,
            'note':'All 3D 8-cell electronic configurations and infinite Gaussian phonon Fock trace included exactly, but t=0 so no phase rigidity.'}

if __name__=='__main__':
    rows=[calc(1),calc(2)]
    data={'T_K':300,'T3_cells':[2,2,2],'two_channels':True,'electron_phonon':{'g_eV':G,'omega_eV':OMEGA,'sigma':.15},
          'finite_density_exact_atomic_thermal_results':rows,
          'scope':'Exactly solvable 3D atomic limit t=0; DOES NOT calculate the 300K superconducting phase of the finite-hopping R21 target.'}
    (ROOT/'results/r25_atomic_finite_density.json').write_text(json.dumps(data,indent=2))
    for row in rows:print('R25_ATOMIC_3D',row)
    assert rows[1]['electronic_configurations']==14400
