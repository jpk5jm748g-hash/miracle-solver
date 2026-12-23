#!/usr/bin/env python3
"""R11: exact positive-spring Z2 holonomy and propagating toroidal phonons.

The model is a scalar guided-displacement mass/spring network, NOT a proof of
full-vector monolithic solid-torus transport.  Uses exact rational inequalities
for the Gaussian and heat-trace certification and independent numerical checks.
"""
from __future__ import annotations
import json
import math
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results'
FIG = ROOT / 'figures'
OUT.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
P = np.array([[0, 1], [1, 0]], dtype=int)
I2 = np.eye(2, dtype=int)


def scalar_cycle(stiffness, sign):
    """Weighted Laplacian on a cycle, seam is sign=+1 (ordinary), -1 (twisted)."""
    n = len(stiffness)
    a = np.zeros((n, n), float)
    for j, k in enumerate(stiffness):
        s = sign if j == n-1 else 1
        v = (j + 1) % n
        a[j, j] += k
        a[v, v] += k
        a[j, v] -= s * k
        a[v, j] -= s * k
    return a


def full_two_rail(stiffness, joins):
    n = len(stiffness)
    a = np.zeros((2*n, 2*n), float)
    for j, k in enumerate(stiffness):
        nxt = (j + 1) % n
        w = joins[j]
        d = np.zeros((2, 2*n))
        d[:, 2*j:2*j+2] -= w
        d[:, 2*nxt:2*nxt+2] += np.eye(2)
        a += k * d.T @ d
    return a


def disk_cross_section():
    """Connected 7-node disk graph: center + hexagonal rim, scalar DOF."""
    h = np.zeros((7, 7))
    for v in range(1, 7):
        for x, y, k in [(0, v, 0.7), (v, 1 + (v % 6), 0.4)]:
            h[x, x] += k
            h[y, y] += k
            h[x, y] -= k
            h[y, x] -= k
    return h


def run():
    n = 12
    stiffness = np.ones(n)
    joins = [I2.copy() for _ in range(n)]
    joins[-1] = P.copy()
    hol = I2.copy()
    for w in joins:
        hol = w @ hol
    assert np.array_equal(hol, P)
    # Relabel sites arbitrarily; the Wilson product is unchanged by conjugation.
    flip = [0,1,1,0,1,0,0,1,0,1,1,0]
    g = [P.copy() if x else I2.copy() for x in flip]
    changed = [g[(j+1) % n] @ joins[j] @ g[j].T for j in range(n)]
    hol_g = I2.copy()
    for w in changed:
        hol_g = w @ hol_g
    assert np.array_equal(hol_g, g[0] @ hol @ g[0].T)
    # Assemble exact passive two-rail stiffness matrix.
    l = full_two_rail(stiffness, joins)
    ev = np.linalg.eigvalsh(l)
    l_plus = scalar_cycle(stiffness, +1)
    l_minus = scalar_cycle(stiffness, -1)
    ref = np.sort(np.r_[np.linalg.eigvalsh(l_plus), np.linalg.eigvalsh(l_minus)])
    assert np.max(np.abs(ev-ref)) < 2e-13
    gap = 4*math.sin(math.pi/(2*n))**2
    assert abs(np.linalg.eigvalsh(l_minus)[0]-gap) < 1e-13
    assert abs(np.linalg.eigvalsh(l_plus)[0]) < 1e-13

    # Genuine T^3 bulk comparison is a tensor-product reference; finite D^2 transverse
    # graph realizes a discrete solid-torus cross-section with boundary.
    lc = disk_cross_section()
    cross_eigs = np.linalg.eigvalsh(lc)
    assert abs(cross_eigs[0]) < 2e-14 and cross_eigs[1] > 0
    k_g = 1.0
    h_odd = np.kron(l_minus, np.eye(7))+np.kron(np.eye(n), lc)+k_g*np.eye(7*n)
    h_even = np.kron(l_plus, np.eye(7))+np.kron(np.eye(n), lc)+k_g*np.eye(7*n)
    h_all = np.kron(l, np.eye(7))+np.kron(np.eye(2*n),lc)+k_g*np.eye(14*n)
    spectrum_odd = np.linalg.eigvalsh(h_odd)
    spectrum_even = np.linalg.eigvalsh(h_even)
    assert abs(spectrum_odd[0]-(k_g+gap))<1e-12
    assert abs(spectrum_even[0]-k_g)<1e-12
    assert np.max(np.abs(np.linalg.eigvalsh(h_all)-np.sort(np.r_[spectrum_even,spectrum_odd])))<1e-12

    # One traveling normal mode has exactly nonzero current; the opposite wave carries
    # the opposite current, as required by ordinary passive time-reversal invariance.
    q = math.pi/n
    omega = math.sqrt(k_g+gap)
    J = omega*math.sin(q)/2
    E = omega**2/2
    v_g = math.sin(q)/omega
    assert J > 0 and abs(J/E-v_g)<2e-15
    mode = np.exp(1j*q*np.arange(n))/math.sqrt(n)
    assert np.linalg.norm((l_minus+k_g*np.eye(n))@mode-omega**2*mode)<1e-13

    # Gaussian stiffness perturbations: event |Z_j|<=5 for all 12 bonds.
    epsilon = F(1,500)  # relative manufacturing scale
    t_cap = 5
    minimum_factor = F(1) - epsilon*t_cap  # 99/100
    assert minimum_factor == F(99,100)
    gauss_series = sum(F(25,2)**k/F(math.factorial(k)) for k in range(18))
    assert gauss_series > 240000  # e^{25/2} exceeds 240000 by positive Taylor terms
    # Hence 1-2*N*e^{-25/2} > 1-24/240000=0.9999, without floating-point inference.
    prob_cert = F(1) - F(2*n,240000)
    assert prob_cert == F(9999,10000)
    robust_bound = float(minimum_factor)*gap
    rng=np.random.default_rng(20261116)
    z=rng.normal(size=n)
    assert np.max(np.abs(z))<t_cap
    k_rand=1+float(epsilon)*z
    l_rand=scalar_cycle(k_rand,-1)
    sample_gap=float(np.linalg.eigvalsh(l_rand)[0])
    assert sample_gap >= robust_bound - 1e-13

    # Fixed-time stability of the counterpropagating component of a positive-frequency
    # normal mode (not a power-efficiency or infinite-time transport guarantee).
    bound_delta=4*float(epsilon)*t_cap
    T=1.0
    back_amp_bound=T*bound_delta/(2*math.sqrt(k_g))
    ew,vec=np.linalg.eigh(l_rand+k_g*np.eye(n))
    travel=vec@(np.exp(-1j*np.sqrt(ew)*T)*(vec.conj().T@mode))
    ideal=np.exp(-1j*omega*T)*mode
    numerical_error=float(np.linalg.norm(travel-ideal))
    opposite=np.exp(-1j*q*np.arange(n))/math.sqrt(n)
    backward_amplitude=abs(np.vdot(opposite, travel))
    assert numerical_error <= back_amp_bound+1e-13
    assert backward_amplitude <= back_amp_bound+1e-13
    assert (1-back_amp_bound)**2 >= 0.9604-1e-12

    # Gaussian heat-kernel equality in an exactly uniform antiperiodic cycle.
    # e^6 < 500 established as a rational Taylor + geometric tail inequality.
    partial = sum(F(6**j,math.factorial(j)) for j in range(20))
    tail = F(6**20, math.factorial(20)) * F(21,15)
    assert partial+tail < 500
    heat_lower = F(4*n*3**n,500*math.factorial(n))
    mp.mp.dps=70
    tm=mp.mpf(3)
    minus=mp.fsum([mp.e**(-tm*4*mp.sin(mp.pi*(2*j+1)/(2*n))**2) for j in range(n)])
    plus=mp.fsum([mp.e**(-tm*4*mp.sin(mp.pi*j/n)**2) for j in range(n)])
    heat_direct=plus-minus
    heat_bessel=4*n*mp.exp(-2*tm)*mp.fsum([mp.besseli((2*r+1)*n,2*tm) for r in range(7)])
    assert abs(heat_direct-heat_bessel)<mp.mpf('1e-55')
    assert heat_direct>mp.mpf(heat_lower.numerator)/heat_lower.denominator

    # Waveguide current figure + actual mechanical seam geometry (illustrative only).
    plt.rcParams.update({'font.size':9, 'axes.labelsize':10, 'axes.titlesize':11})
    angle=np.linspace(0,2*np.pi,500)
    fig,ax=plt.subplots(figsize=(7.1,3.8))
    for rad,col,label in [(1.00,'#126b90','rail 1'),(0.72,'#ca6c3f','rail 2')]:
        ax.plot(rad*np.cos(angle),rad*np.sin(angle),lw=2.0,c=col,label=label)
    theta=2*np.pi*np.arange(n)/n
    for rad,col in [(1.0,'#126b90'),(0.72,'#ca6c3f')]:
        ax.scatter(rad*np.cos(theta),rad*np.sin(theta),s=20,color=col,zorder=5)
    # The two seam links are the only pairwise crossed links; drawn schematically.
    ax.plot([.92, .76],[-.08,.08],lw=2.6,c='black')
    ax.plot([.76, .92],[-.08,.08],lw=2.6,c='black')
    ax.annotate('positive cross-springs\n(seam exchange P)',xy=(.80,0),xytext=(1.25,.4),
                arrowprops=dict(arrowstyle='->',lw=.8),fontsize=9)
    ax.set_xlim(-1.23,1.87);ax.set_ylim(-1.22,1.23)
    ax.set_aspect('equal');ax.axis('off');ax.legend(loc='upper left',frameon=False)
    fig.tight_layout();fig.savefig(FIG/'fig22_r11_positive_seam.pdf',bbox_inches='tight');plt.close(fig)

    fig,ax=plt.subplots(figsize=(7.1,3.7))
    q_grid=np.linspace(-np.pi,np.pi,600)
    ax.plot(q_grid,1+4*np.sin(q_grid/2)**2,c='#555555',lw=1.3,label='continuous dispersion')
    qp=2*np.pi*np.arange(n)/n
    qp=(qp+np.pi)%(2*np.pi)-np.pi
    qm=((2*np.arange(n)+1)*np.pi/n+np.pi)%(2*np.pi)-np.pi
    ax.scatter(qp,1+4*np.sin(qp/2)**2,s=30,c='#126b90',label='ordinary (+)')
    ax.scatter(qm,1+4*np.sin(qm/2)**2,s=35,marker='x',c='#bd563b',label='Möbius (-)')
    ax.axhline(1+gap,ls='--',c='#bd563b',lw=.9)
    ax.set(xlabel='circumferential wave number q (rad/cell)',ylabel=r'$m\omega^2$ (normalized stiffness)',
           title='R11: half-step quantization from a passive exchange seam')
    ax.set_xticks([-np.pi,-np.pi/2,0,np.pi/2,np.pi],['-π','-π/2','0','π/2','π'])
    ax.legend(loc='upper center',ncol=3,fontsize=8)
    fig.tight_layout();fig.savefig(FIG/'fig23_r11_twisted_dispersion.pdf');plt.close(fig)

    fig,ax=plt.subplots(figsize=(7.1,3.6))
    ts=np.linspace(.2,6,80)
    dvals=[]; lower=[]
    for a in ts:
        evp=2-2*np.cos(2*np.pi*np.arange(n)/n)
        evm=2-2*np.cos((2*np.arange(n)+1)*np.pi/n)
        dvals.append(np.sum(np.exp(-a*evp))-np.sum(np.exp(-a*evm)))
        lower.append(4*n*math.exp(-2*a)*a**n/math.factorial(n))
    ax.plot(ts,dvals,label='exact heat-trace difference',c='#126b90',lw=2)
    ax.plot(ts,lower,label='positive winding lower bound',c='#bd563b',ls='--',lw=1.5)
    ax.set(xlabel='heat time t (κ = 1)',ylabel=r'$\mathrm{Tr}(e^{-tL_+})-\mathrm{Tr}(e^{-tL_-})$',
           title='R11: positive winding contribution of Z₂ holonomy')
    ax.legend(frameon=False,fontsize=9)
    fig.tight_layout();fig.savefig(FIG/'fig24_r11_heat_winding.pdf');plt.close(fig)

    result={
      'model':'passive two-rail guided-mass spring network on toroidal disk graph',
      'n_longitudinal':n,'n_transverse':7,'n_total_scalar_dof':14*n,
      'holonomy':hol.tolist(), 'holonomy_after_site_relablings':hol_g.tolist(),
      'mass':1,'foundation':k_g,'longitudinal_stiffness':1,
      'first_antiperiodic_stiffness_gap':gap,
      'solid_torus_even_smallest_omega_squared':float(spectrum_even[0]),
      'solid_torus_odd_smallest_omega_squared':float(spectrum_odd[0]),
      'lowest_odd_traveling_q_rad_per_cell':q,
      'lowest_odd_traveling_frequency':omega,
      'traveling_energy_per_cell_amplitude_one':E,
      'time_averaged_positive_energy_current':J,
      'group_velocity_cells_per_unit_time':v_g,
      'current_over_energy_density':J/E,
      'gaussian_relative_std':'1/500','gaussian_event_cap':5,
      'gaussian_probability_certified_strictly_greater_than':'9999/10000',
      'gaussian_event_gap_lower':robust_bound,
      'gaussian_sample_max_abs_Z':float(np.max(np.abs(z))),
      'sample_odd_gap':sample_gap,
      'finite_time_T':T,
      'finite_time_modal_norm_error_upper':back_amp_bound,
      'finite_time_actual_norm_error':numerical_error,
      'finite_time_counterpropagating_amplitude':backward_amplitude,
      'finite_time_modal_retention_lower':(1-back_amp_bound)**2,
      'smooth_scalar_solid_torus_R':2,
      'smooth_scalar_solid_torus_a':'1/2',
      'smooth_scalar_even_ground_squared_frequency':1,
      'smooth_scalar_odd_ground_squared_frequency_lower':'26/25',
      'smooth_scalar_odd_ground_squared_frequency_upper_exact':'1+(4-sqrt(15))/2',
      'smooth_scalar_odd_ground_squared_frequency_upper_numeric':1+(4-math.sqrt(15))/2,
      'heat_trace_t':3,
      'heat_trace_positive_exact_rational_lower':[heat_lower.numerator,heat_lower.denominator],
      'heat_trace_actual_high_precision':mp.nstr(heat_direct,55),
      'heat_trace_bessel_identity_difference':mp.nstr(abs(heat_direct-heat_bessel),8),
      'proof_scope':'exact ring and tensor-product disk lattice; scalar smooth 3D ideal flat-bundle proof in paper; not monolithic full-vector elasticity certification',
    }
    (OUT/'r11_exact_holonomy_transport.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(result,indent=2,ensure_ascii=False))
    return result

if __name__=='__main__':
    run()
