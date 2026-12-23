#!/usr/bin/env python3
"""Exact diagonalization / finite-volume spectral-moment check for Hubbard ring.
Uses hbar=kB=e=a=1. Zero phonon coupling is a controlled Hamiltonian subclass.
"""
import json
import numpy as np
from scipy.linalg import eigh

N_SITE = 3
N_ORB = 2*N_SITE
DIM = 1 << N_ORB
T_HOP = 1.0
U = 3.2
V_SITE = [0.2, -0.5, 0.4]  # a fixed Gaussian-disorder realization, not claimed sampled
BETA = 1.3

def fermi_hop(bra, src, dst):
    if not (bra & (1 << src)) or (bra & (1 << dst)):
        return None
    s1 = (-1) ** ((bra & ((1 << src)-1)).bit_count())
    mid = bra ^ (1 << src)
    s2 = (-1) ** ((mid & ((1 << dst)-1)).bit_count())
    return (mid | (1 << dst)), s1*s2

h = np.zeros((DIM,DIM),complex)
j = np.zeros_like(h)
k = np.zeros_like(h)
for ket in range(DIM):
    diag = 0.0
    for x in range(N_SITE):
        up = int(bool(ket & (1 << (2*x))))
        dn = int(bool(ket & (1 << (2*x+1))))
        diag += U*up*dn + V_SITE[x]*(up+dn)
    h[ket,ket] += diag
    for x in range(N_SITE):
        y = (x+1) % N_SITE
        for spin in [0,1]:
            dest_spin = 1-spin if x == N_SITE-1 else spin
            src = 2*x+spin
            dst = 2*y+dest_spin
            res = fermi_hop(ket,src,dst)
            if res:
                new, sign = res
                # B = c^dag_y c_x; H_t=-t(B+B^dag)
                # j=i t (B-B^dag); K=t(B+B^dag)
                h[new,ket] += -T_HOP*sign
                j[new,ket] += 1j*T_HOP*sign
                k[new,ket] += T_HOP*sign
                h[ket,new] += -T_HOP*sign
                j[ket,new] += -1j*T_HOP*sign
                k[ket,new] += T_HOP*sign

for name, mat in [('H',h),('J',j),('K',k)]:
    assert np.max(np.abs(mat-mat.conj().T)) < 1e-13, name

en, vec = eigh(h)
p = np.exp(-BETA*(en-en[0]));p/=p.sum()
je = vec.conj().T @ j @ vec
ke = vec.conj().T @ k @ vec
kavg = float(np.sum(p*ke.diagonal().real)) / N_SITE
Delta = en[None,:]-en[:,None]
weights = np.zeros((DIM,DIM),float)
# normalized Duhamel weights integral_0^1 p_n^(1-s) p_m^s ds.
for n in range(DIM):
    for m in range(DIM):
        d = Delta[n,m]
        if abs(d) < 1e-10:
            weights[n,m] = p[n]
        else:
            weights[n,m] = p[n]*(-np.expm1(-BETA*d))/(BETA*d)
wJ = weights*np.abs(je)**2 / N_SITE
is_reg = abs(Delta) > 1e-10
c0 = float(wJ.sum())
cinf = float(wJ[~is_reg].sum())
sreg = float(np.pi*BETA*wJ[is_reg].sum())
D = kavg-BETA*(c0-cinf)
second_spectral = float(np.pi*BETA*(wJ*Delta**2).sum())
comm = h @ j - j @ h
double = j @ comm - comm @ j
eig_double = vec.conj().T @ double @ vec
second_comm = float(np.pi*np.sum(p*eig_double.diagonal().real)/N_SITE)

# tail bound at Omega=2.0 in a point spectrum using positive transition weights.
Om=2.0
tail = float(np.pi*BETA*wJ[abs(Delta)>=Om].sum())
tail_bound = second_comm / Om**2
low_window = float(np.pi*BETA*wJ[abs(Delta)<Om].sum())
low_window_bound = max(0.,sreg-tail_bound)
eta=2.0
sigma_eta = float(np.pi*BETA*(wJ[is_reg]*np.exp(-Delta[is_reg]**2/(2*eta**2))).sum()/(np.sqrt(2*np.pi)*eta))
sigma_eta_lower=max(0.,sreg-second_comm/(2*eta**2))/(np.sqrt(2*np.pi)*eta)
sigma_eta_upper=sreg/(np.sqrt(2*np.pi)*eta)

time=0.25
ct = float((wJ*np.cos(Delta*time)).sum())
ct_lower = c0-time**2*(second_comm/(np.pi*BETA))/2

# finite-volume high-T trace identities (no fitted transport coefficient)
trace_j2 = float(np.trace(j@j).real/DIM/N_SITE)
trace_k2 = float(np.trace(k@k).real/DIM/N_SITE)

out = {
 'system':'Lx=3, Ly=Lz=1 slice; spin-flip Z2 boundary; g=0 Hubbard sector',
 'hilbert_dim':DIM,'beta':BETA,'U':U,'onsite_potentials':V_SITE,
 'V_sites':N_SITE,'chi_J_beta_C0': BETA*c0,
 'C0':c0,'Cinfty':cinf,
 'K_over_V':kavg, 'regular_optical_weight':sreg,
 'drude_coefficient_without_pi':D,
 'sumrule_residual': (sreg+np.pi*D)-np.pi*kavg,
 'second_moment_spectral':second_spectral,
 'second_moment_commutator':second_comm,
 'second_moment_residual':second_spectral-second_comm,
 'tail_Omega':Om, 'tail_weight':tail, 'tail_upper_bound':tail_bound,
 'low_window_weight':low_window, 'low_window_lower_bound':low_window_bound,
 'eta':eta, 'gaussian_smoothed_regular_sigma':sigma_eta,
 'gaussian_sigma_lower':sigma_eta_lower,'gaussian_sigma_upper':sigma_eta_upper,
 'C_t':ct, 'C_t_lower_bound':ct_lower,
 'infinite_T_J2_per_V':trace_j2,'infinite_T_K2_per_V':trace_k2
}
# Regression certificate: exact algebraic checks and positive-measure bounds.
assert abs(out['sumrule_residual']) < 1e-10
assert abs(out['second_moment_residual']) < 1e-10
assert 0 <= out['tail_weight'] <= out['tail_upper_bound']+1e-10
assert out['low_window_weight']+1e-10 >= out['low_window_lower_bound']
assert out['gaussian_sigma_lower']-1e-10 <= out['gaussian_smoothed_regular_sigma'] <= out['gaussian_sigma_upper']+1e-10
assert out['C_t']+1e-10 >= out['C_t_lower_bound']
assert abs(out['infinite_T_J2_per_V']-T_HOP**2) < 1e-12
assert abs(out['infinite_T_K2_per_V']-T_HOP**2) < 1e-12
print(json.dumps(out, indent=2))
with open('verified_results.json','w') as f: json.dump(out,f,indent=2)
