#!/usr/bin/env python3
"""Finite-band microscopic free-fermion reservoir and local-dot discriminator.
Analytic spectral-density and norm inequalities are exact; quadrature and finite
chain checks are floating benchmarks and do not represent a measured bath.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import math,json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.constants import hbar,e
J=F(1,5); lam=F(115,10**6); alpha=lam**2/(2*J**2); Gamma=lam**2/J
assert 0<alpha<F(1,20)
# Uniform L1 bound from Lorentzian: pi>3; no bound states for alpha<1.
L1=F(8,3)*alpha/(1-2*alpha)+F(2,3)*alpha
assert L1<4*alpha
# Use theta with E=Gamma tan(theta), cancel the narrow Lorentzian peak.
Jf=float(J);gf=float(Gamma);af=float(alpha);hb=hbar/e*1e12
thmax=math.atan(2*Jf/gf)
def ratio(theta):
    E=gf*math.tan(theta);x=E/(2*Jf)
    return math.sqrt(max(0.,1-x*x))/(1-2*af*math.sin(theta)**2)
# The exact density is rho_L times ratio, and rho_L dE=dtheta/pi.
# Adaptive integration away from the narrow high-frequency endpoint is a
# diagnostic, not a proof; the analytic total-variation bound is authoritative.
mass=2/math.pi*quad(ratio,0,thmax,epsabs=2e-9,limit=1000)[0]
assert abs(mass-1)<1e-6
# An independent finite-chain check uses a shorter observation time, before
# any significant reflected wave reaches the boundary (not a rigorous error
# estimate for the infinite lead). Coupling parity is number-conserving.
N=256;diag=np.zeros(N+1);off=np.r_[float(lam),np.full(N-1,Jf)]
w,Q=eigh_tridiagonal(diag,off);weights=Q[0,:]**2
short=[]
for time in [.01,.1,.2]:
    u=np.sum(weights*np.exp(-1j*w*time/hb));par=float(abs(u)**2);p0=math.exp(-2*gf*time/hb)
    assert abs(par-p0)<float(8*alpha)+1e-10
    short.append(dict(time_ns=time,finite_chain_parity=par,lorentzian_parity=p0,error=abs(par-p0)))
# Local Andreev alternative: rank-two low plane |E|<=1 micro-eV,
# complement spectral distance >=40 micro-eV, cross coupling <=5 micro-eV.
gH=F(4,100);eps=F(1,1000);c=F(5,1000)
far=2*(c/(gH-eps))**2;near=F(9991,10000);eta=F(45,100)
assert far+eta<F(1,2)<near-eta
# Explicit 4x4 C-real (C=K) local-dot plus gapped complement check.
A=np.array([[0.,.0005],[-.0005,0.]]);B=np.array([[0.,.04],[-.04,0.]]);V=.005*np.eye(2)
H=1j*np.block([[A,V],[-V.T,B]])
w,Q=np.linalg.eigh(H);idx=np.argsort(abs(w))[:2];actual=float(np.sum(abs(Q[2:,idx])**2));elow=float(np.max(abs(w[idx])))
assert elow<.001 and actual<float(far)
out=dict(scope='specified free-fermion lead and constrained local-dot alternative, not environmental calibration or arbitrary ABS exclusion',reservoir=dict(J_meV=float(J),coupling_meV=float(lam),alpha_exact=str(alpha),Gamma_meV=float(Gamma),parity_decay_rate_per_ns=2*gf/hb,L1_upper=float(4*alpha),uniform_parity_error_upper=float(8*alpha),density_mass_quadrature=mass,markov_parity_at_50ns=math.exp(-2*gf*50/hb),short_finite_chain_checks=short),local_ABS=dict(complement_gap_meV=float(gH),low_window_meV=float(eps),coupling_upper_meV=float(c),far_end_trace_upper=float(far),majorana_both_end_trace_lower=float(near),readout_error_tolerance=float(eta),threshold=.5,example_low_abs_energy_meV=elow,example_far_trace=actual))
Path(__file__).with_name('r19_bath_results.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS R19 bath and discriminator',json.dumps(out,indent=2))
