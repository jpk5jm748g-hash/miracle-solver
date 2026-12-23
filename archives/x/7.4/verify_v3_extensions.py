#!/usr/bin/env python3
"""Reproducible V3 checks of high-temperature optical handoff and Gaussian Chernoff bound.

Finite-volume high-T transition is exact as beta->0. The ED sample is a
3-site ring (1D slice) with Z2 spin-exchange seam, not a 3D finite-volume
conductivity measurement. Independent Gaussian graph identity holds for a
3D torus for all L>=3.
"""
import json, contextlib, io, runpy
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
with contextlib.redirect_stdout(io.StringIO()):
    vars = runpy.run_path(str(Path(__file__).with_name('verify_transport.py')))
H, J, K = vars['h'], vars['j'], vars['k']
V = vars['N_SITE']; DIM = vars['DIM']
en, z = eigh(H); je=z.conj().T@J@z; ke=z.conj().T@K@z
De = en[None,:]-en[:,None]
reg = np.abs(De) > 1e-9
tracial_w = np.abs(je)**2/(V*DIM)
tracial_zero = float(tracial_w[~reg].sum())
tracial_nonzero = float(tracial_w[reg].sum())
tracial_mass = float(tracial_w.sum())
eta=2.0
f = np.exp(-De**2/(2*eta*eta))
tracial_smooth = float(np.pi*np.sum(tracial_w*f)/(np.sqrt(2*np.pi)*eta))
m2 = float(np.sum(tracial_w*De**2))
assert abs(tracial_mass-vars['T_HOP']**2)<1e-12
assert abs(float(np.trace(J@J).real/DIM/V)-float(np.trace(K@K).real/DIM/V))<1e-13

checks=[]
for beta in [0.5,0.1,0.025,0.00625,0.0015625]:
    p = np.exp(-beta*(en-en.min())); p/=p.sum()
    dw=np.empty_like(De)
    # (p_n-p_m)/(beta*(E_m-E_n)) with stable arithmetic
    for n in range(DIM):
        for m in range(DIM):
            d=De[n,m]
            dw[n,m]=p[n] if abs(d)<1e-9 else p[n]*(-np.expm1(-beta*d))/(beta*d)
    w = dw*np.abs(je)**2/V
    reg_mass = float(np.pi*w[reg].sum())  # sigma_reg mass divided by beta
    kavg=float(np.real(np.sum(p*np.diag(ke)))/V)
    Dscaled=kavg/beta-reg_mass/np.pi
    full_mass = reg_mass+np.pi*Dscaled
    # Gaussian test (full response = reg + signed zero-mode contribution)
    smooth_scaled = float((np.pi*np.sum(w[reg]*f[reg])+np.pi*Dscaled)/(np.sqrt(2*np.pi)*eta))
    checks.append({'beta':beta,'reg_over_beta':reg_mass,'reg_limit':np.pi*tracial_nonzero,
                   'drude_over_beta':Dscaled,'drude_limit':tracial_zero,
                   'total_over_beta':full_mass,'total_limit':np.pi*tracial_mass,
                   'gaussian_over_beta':smooth_scaled,'gaussian_limit':tracial_smooth,
                   'gaussian_abs_error':abs(smooth_scaled-tracial_smooth)})
assert checks[-1]['gaussian_abs_error'] < checks[0]['gaussian_abs_error']
assert abs(checks[-1]['total_over_beta']-np.pi*tracial_mass)<0.03
assert abs(checks[-1]['drude_over_beta']-tracial_zero)<0.03

# 3D iid gaussian quadratic form. Deterministic Wick traces, Chernoff threshold.
L=4; Vol=L**3; W=0.8; U=3.2
ones = np.eye(L)
S=np.roll(ones, 1, axis=0)
A1=2*ones-S-S.T
A3=np.kron(A1,np.eye(L*L))
trA=float(np.trace(A3));trA2=float(np.trace(A3@A3));opnorm=float(np.linalg.eigvalsh(A3).max())
assert abs(trA-2*Vol)<1e-12 and abs(trA2-6*Vol)<1e-12 and opnorm<=4+1e-12
x=4.
threshold=2*W*W*np.sqrt(6*x/Vol)+8*W*W*x/Vol
center=U*U/2+2*W*W
rng=np.random.default_rng(20261121)
n=30000
v=rng.normal(0,W,size=(n,L,L,L))
Q=U*U/2+np.mean((v-np.roll(v,-1,axis=1))**2,axis=(1,2,3))
tail_freq=float(np.mean(np.abs(Q-center)>=threshold))
bound=2*np.exp(-x)
assert tail_freq<=bound+0.01
res={'v3_title':'High-temperature optical spectral handoff and exponential Gaussian curvature concentration',
     'benchmark':'g=0 3-site spin-exchange Hubbard, 64-state ED, tested smooth optical spectrum',
     'tracial_zero_frequency_mass':tracial_zero,
     'tracial_nonzero_frequency_mass':tracial_nonzero,
     'tracial_mass':tracial_mass,
     'tracial_second_frequency_moment':m2,
     'tracial_gaussian_test_response':tracial_smooth,
     'scaled_optical_beta_checks':checks,
     'gaussian_3D':{'L':L,'volume':Vol,'W':W,'U':U,'trA':trA,'trA2':trA2,'max_eigenvalue':opnorm,
                    'mean':center,'variance_exact':12*W**4/Vol,'chernoff_x':x,
                    'two_sided_threshold':threshold,'theoretical_probability_upper':bound,
                    'samples':n,'observed_tail_frequency':tail_freq},
     'status':'Only finite-volume ED and Gaussian finite-L probabilistic checks computed. Thermodynamic weak optical limit proved analytically under iterated beta then L limits; no dc calculation.'}
Path('verified_v3_results.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
