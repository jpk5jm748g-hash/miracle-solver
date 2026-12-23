#!/usr/bin/env python3
"""R17 microscopic thermodynamic continuation and 300 K normal-state witness.

The global oscillator uses the R15 density-wave Gaussian with a width
proportional to system length, to test the extensive-profile continuation.
All state energies are exact coherent-state VARIATIONAL upper bounds,
not exact many-body ground energies. The local phonon coupling is constructed
from an l1-normalized periodic Gaussian with width 0.85 lattice cells.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from scipy.constants import Boltzmann, elementary_charge
ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
G=0.055; OMEGA=0.112; U0=0.070; USCREEN=0.016
SIGMA_MACRO=0.35; SIGMA_LOCAL=0.85; T=300
KT=Boltzmann*T/elementary_charge

def sites_dist(L):
    d=np.minimum(np.arange(L),L-np.arange(L)).astype(float)
    return d

def macro_trial(L):
    assert L%2==0 and L>=4
    d=sites_dist(L)
    Y,Z=np.meshgrid(d,d,indexing='ij')
    # Periodic minimum-image Gaussian with a macroscopic transverse width.
    profile=np.exp(-(Y**2+Z**2)/(2*(SIGMA_MACRO*L)**2))
    V=L**3
    c=float(profile.mean())
    # Opposite-spin screened interaction .070 delta + .016 exp(-distance)
    # on the occupied x-even (a=0) sublattice; P=V/2 occupied orbital sites.
    X=np.arange(0,L,2)
    R=np.sqrt(d[X,None,None]**2 +Y[None,:,:]**2+Z[None,:,:]**2)
    screened_sum=float(np.exp(-R).sum())
    interaction_per_cell=0.5*(U0+USCREEN*screened_sum)
    rho=V*c
    # <H_el> has zero hopping on this number-eigenstate product trial.
    Eint=V*interaction_per_cell
    Eglob=Eint+OMEGA/2 - G**2/OMEGA*rho**2
    Ekac=Eint+OMEGA/2 - (G/np.sqrt(V))**2/OMEGA*rho**2
    return dict(L=L,V=V,occupied_each_spin=V//2,electrons=V,
                gaussian_mean_c=c,charge_Q=round(rho,9),
                screened_repulsion_sum=screened_sum,
                electron_repulsion_per_cell_eV=interaction_per_cell,
                fixed_g_trial_E_per_cell_eV=Eglob/V,
                kac_scaled_trial_E_per_cell_eV=Ekac/V,
                fixed_g_negative_per_cell_eV=-G**2/OMEGA*V*c*c,
                kac_negative_per_cell_eV=-G**2/OMEGA*c*c)

def fixed_width_global(L,sigma=SIGMA_LOCAL):
    # Literal fixed microscopic width across x; opposite to the macroscopic-width family.
    d=sites_dist(L)
    S1=float(np.exp(-d*d/(2*sigma*sigma)).sum())
    # Fully spin-paired even-x occupied orbital, one electron per cell overall.
    Q=L*S1*S1
    V=L**3
    return dict(L=L,V=V,sigma_fixed_cells=sigma,one_direction_gaussian_norm=S1,
                canonical_trial_Q=Q,phonon_energy_shift_total_eV=-G**2/OMEGA*Q*Q,
                phonon_energy_shift_per_cell_eV=-G**2/OMEGA*S1**4/L,
                operator_rho_norm_upper_bound=4*L*S1*S1)

def local_gaussian(L,sigma=SIGMA_LOCAL):
    d=sites_dist(L)
    R2=d[:,None,None]**2+d[None,:,None]**2+d[None,None,:]**2
    w=np.exp(-R2/(2*sigma*sigma))
    w/=w.sum()
    S2=float(np.sum(w*w))
    overlap_nearest=float(np.sum(w*np.roll(w,1,axis=0)))
    onsite_attraction=2*G**2/OMEGA*S2
    bare_onsite=U0+USCREEN
    threshold=np.sqrt(bare_onsite*OMEGA/(2*S2))
    relative_hopping_vacuum_at_g=float(np.exp(-(G/OMEGA)**2*(S2-overlap_nearest)))
    relative_hopping_vacuum_at_gcrit=float(np.exp(-(threshold/OMEGA)**2*(S2-overlap_nearest)))
    # Matching the independent R10 local-BCS attraction is a diagnostic, not a model fit.
    attraction_benchmark=1.42483
    coupling_for_benchmark=float(np.sqrt((bare_onsite+attraction_benchmark)*OMEGA/(2*S2)))
    relative_hopping_at_benchmark=float(np.exp(-(coupling_for_benchmark/OMEGA)**2*(S2-overlap_nearest)))
    return dict(L=L,sigma_cells=sigma,w_l1=float(w.sum()),w_l2sq=S2,nearest_gaussian_overlap=overlap_nearest,
                vacuum_hopping_factor_at_existing_g=relative_hopping_vacuum_at_g,
                vacuum_hopping_factor_at_threshold_g=relative_hopping_vacuum_at_gcrit,
                benchmark_attraction_eV=attraction_benchmark,
                g_for_benchmark_attraction_eV=coupling_for_benchmark,
                vacuum_hopping_factor_at_benchmark_coupling=relative_hopping_at_benchmark,
                induced_static_onsite_pair_attraction_eV=onsite_attraction,
                residual_onsite_pair_repulsion_eV=bare_onsite-onsite_attraction,
                threshold_g_for_net_onsite_attraction_eV=threshold,
                absolute_max_onsite_attraction_over_normalized_gaussians_eV=2*G**2/OMEGA)

def normal_band(N):
    assert N%4==0
    p=2*np.pi*np.arange(N)/N
    # Change of variables u=4*kx is measure preserving in the continuum.
    # Use identical quadrature nodes for u,ky,kz; vx still has the factor four.
    x=np.cos(p)[:,None,None]; y=np.cos(p)[None,:,None]; z=np.cos(p)[None,None,:]
    e=-1.6*(x+y+z)
    filling=0.64
    mu=brentq(lambda m: float(expit((m-e)/KT).mean()-filling),-4.9,4.9,xtol=2e-13)
    f=expit((mu-e)/KT)
    fprime=f*(1-f)/KT
    v2x=(6.4*np.sin(p))[:,None,None]**2
    v2y=(1.6*np.sin(p))[None,:,None]**2
    v2z=(1.6*np.sin(p))[None,None,:]**2
    # 3 identical bands, 2 spins. Uniform-in-vector-potential optical Drude.
    D=np.array([float((fprime*v2x).mean()),float((fprime*v2y).mean()),float((fprime*v2z).mean())])*6
    # Pair matrix eigenvalue in single orbital for a free spin-independent Gaussian state.
    # Translational invariance and Cauchy-Schwarz => q=0 maximizes sum_k f(k)f(q-k).
    pair_eigen_max=float((f*f).mean())
    return dict(N=N,quadrature='N per transformed momentum axis u=4*kx, ky, kz',one_spin_band_density=float(f.mean()),mu_eV=mu,
                free_onsite_pair_eigen_max=pair_eigen_max,
                free_onsite_pair_eigen_over_sites=pair_eigen_max/(N**3),
                optical_D_x_eV=D[0],optical_D_y_eV=D[1],optical_D_z_eV=D[2],
                anisotropy_x_to_y=D[0]/D[1],static_normal_Meissner_K=0)

def main():
    rows_global=[macro_trial(L) for L in [4,6,8,10,12,16,20,24]]
    rows_fixed=[fixed_width_global(L) for L in [4,6,8,10,12,16,20,24,32,48,64,96]]
    rows_local=[local_gaussian(L) for L in [6,8,12,16,24,32]]
    rows_normal=[normal_band(N) for N in [48,64,96,128,160,192,256]]
    ans={'parameters':{'g_eV':G,'omega_eV':OMEGA,'bare_local_U_eV':U0+USCREEN,
          'screened_U_prefactor_eV':USCREEN,'macro_gaussian_sigma_fraction_of_L':SIGMA_MACRO,
          'local_gaussian_sigma_cells':SIGMA_LOCAL,'T_K':T,'kBT_eV':KT},
         'global_mode_coherent_trial':rows_global,
         'literal_fixed_width_global_mode':rows_fixed,
         'local_phonon_normalized_gaussian':rows_local,
         'free_threeband_normal_diagnostic':rows_normal,
         'scope':'Variational upper bounds, exact coupling-square identities, and independent normal-state Drude/pair-density diagnostics; not a 300 K superconducting material.'}
    (OUT/'r17_thermodynamic.json').write_text(json.dumps(ans,indent=2))
    print('THERMODYNAMIC SCALING')
    for row in rows_global:
        print(row['L'],f"c={row['gaussian_mean_c']:.8f}",f"Eglobal/V={row['fixed_g_trial_E_per_cell_eV']:.8f}", f"Ekac/V={row['kac_scaled_trial_E_per_cell_eV']:.8f}")
    print('FIXED WIDTH GLOBAL PHONON DILUTION')
    for row in rows_fixed:
        print(row['L'],f"rho={row['canonical_trial_Q']:.6f}",f"Eind/V={row['phonon_energy_shift_per_cell_eV']:.10f}")
    print('LOCAL PHONON')
    for row in rows_local:
        print(row['L'],f"l2sq={row['w_l2sq']:.10f}",f"U_eff={row['residual_onsite_pair_repulsion_eV']:.8f}",f"gcrit={row['threshold_g_for_net_onsite_attraction_eV']:.8f}")
    print('NORMAL METAL')
    for row in rows_normal:
        print(row['N'],f"mu={row['mu_eV']:.8f}",f"pairlam={row['free_onsite_pair_eigen_max']:.8f}",f"Dx={row['optical_D_x_eV']:.6f}",f"Dy={row['optical_D_y_eV']:.6f}",f"ratio={row['anisotropy_x_to_y']:.8f}")
    return ans
if __name__=='__main__':main()
