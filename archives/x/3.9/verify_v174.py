#!/usr/bin/env python3
"""Deterministic numerical/symbolic cross-checks of V174 formulas.

Finite positive spectral atoms only. These are auxiliary tests, NOT a proof
of the true original quartic Hamiltonian's zero Drude atom or a DC limit.
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
import sympy as sp

root=Path(__file__).resolve().parent
eta,omega=sp.symbols('eta omega', positive=True, real=True)
q=1/(eta-sp.I*omega)-2/(2*eta-sp.I*omega)
qt=sp.simplify(q*sp.conjugate(q))
want=omega**2/((eta**2+omega**2)*(4*eta**2+omega**2))
assert sp.simplify(qt-want)==0
assert sp.simplify((2*2*eta/(4*eta**2+omega**2)-eta/(eta**2+omega**2))-3*eta*want)==0
# Independent signed L1 integral exact, kernel sign flips at log2/eta.
t0=sp.log(2)/eta
s=sp.symbols('s',nonnegative=True,real=True)
w=sp.exp(-eta*s)-2*sp.exp(-2*eta*s)
assert sp.simplify(-sp.integrate(w,(s,0,t0))+sp.integrate(w,(s,t0,sp.oo))-1/(2*eta))==0
rng=np.random.default_rng(174)
checks=3
max_error=0.0
for case in range(800):
    n=int(rng.integers(2,12))
    freqs=rng.uniform(0.05,12.0,n)
    masses=rng.uniform(0.001,4.,n)
    if case%3==0:
        freqs[0]=0
    et=float(10**rng.uniform(-2,1.1))
    m=float(masses.sum())
    om2=freqs*freqs
    W=float(np.sum(masses*3*et*om2/((et*et+om2)*(4*et*et+om2))))
    res=1/(et-1j*freqs)-2/(2*et-1j*freqs)
    W_res=float(3*et*np.sum(masses*np.abs(res)**2))
    err=abs(W-W_res)
    max_error=max(max_error,err)
    assert err<1.e-10*max(1,W)
    checks+=1
    # At t>S the exponential kernel has a fixed sign and its tail L1=z/eta.
    S=float(math.log(2)/et+rng.uniform(0.001,6)/et)
    z=math.exp(-et*S)-math.exp(-2*et*S)
    exp1=1-np.exp(-(et-1j*freqs)*S)
    exp2=1-np.exp(-(2*et-1j*freqs)*S)
    part=exp1/(et-1j*freqs)-2*exp2/(2*et-1j*freqs)
    b_norm=math.sqrt(float(np.sum(masses*np.abs(res)**2)))
    part_norm=math.sqrt(float(np.sum(masses*np.abs(part)**2)))
    upper=math.sqrt(m)*z/et
    assert abs(b_norm-part_norm)<=upper+1e-10
    assert 3*et*max(0,part_norm-upper)**2 <= W+1e-10
    assert W <=3*et*(part_norm+upper)**2+1e-10
    checks+=3
    # Jensen/moment-to-wavelet lower bound using conservative moment caps.
    m2=float(np.dot(masses,om2));m4=float(np.dot(masses,om2*om2))
    assert m2>0 and m4>0
    a=m2*(.2+.8*rng.random())
    M4=m4*(1.+2*rng.random())
    ell=a**1.5/(4*et*et*a+M4)
    assert W>=3*et*ell**2-1e-9
    mstar=m*(1+rng.random())
    s_eta=max(math.log(2),max(0,math.log(2*math.sqrt(mstar)/(et*ell))))/et
    partat=(1-np.exp(-(et-1j*freqs)*s_eta))/(et-1j*freqs)-2*(1-np.exp(-(2*et-1j*freqs)*s_eta))/(2*et-1j*freqs)
    finite=float(3*et*np.sum(masses*np.abs(partat)**2))
    lower=3*et*ell**2/4
    assert finite>=lower-1e-10*max(1,lower)
    checks+=2
    # Exact signed temporal covariance integral equals W.  This is a
    # generic stationary positive-spectrum model, NOT a Hamiltonian simulation.
    # Independent oscillatory quadrature with cosine Fourier weights.
    if case%20==0:
        val=0.0
        for f,wt in zip(freqs,masses):
            piece=quad(lambda t: 2*math.exp(-2*et*t)-math.exp(-et*t),
                       0, np.inf, weight='cos',wvar=float(f),
                       epsabs=1.e-9,epsrel=1.e-8,limlst=300)[0]
            val+=wt*piece
        assert abs(val-W)<max(1e-6,1e-6*W), (case,val,W)
        checks+=1
# Verify zero atom and total variance exact after full log-regulator integral:
for case in range(15):
    n=4
    om=np.concatenate(([0.0],rng.uniform(.2,5,n-1)))
    masses=rng.uniform(.1,2,n)
    m=masses.sum();D=masses[0]
    Wt=lambda et: float(np.sum(masses*3*et*om**2/((et*et+om**2)*(4*et*et+om**2))))
    integrated=quad(Wt,0,np.inf,epsabs=1e-8,epsrel=1e-8,limit=300)[0]
    assert abs(integrated-math.log(2)*(m-D))<1e-7
    checks+=1

result={
 'version':'V174', 'date_kst':'2026-11-06',
 'auxiliary_checks_passed':checks,
 'symbolic_kernel_and_L1_norm':'PASS',
 'finite_positive_spectral_test_cases':800,
 'exact_wavelet_factorization':'PASS',
 'finite_time_spectral_certificates':'PASS',
 'physical_moment_upper_lower_interface':'PASS for specified moment inequalities',
 'integrated_wavelet_sum_rule':'PASS on 15 positive atomic measures',
 'max_wavelet_kernel_roundoff':max_error,
 'original_true_fixed_g_Drude_zero':'NOT CLOSED',
 'original_true_fixed_g_DC_positive_finite':'NOT CLOSED',
 'nonlinear_N2_Fourier':'NOT CLOSED',
 'scope_note':'No random spectra are passed off as the genuine quartic Gibbs spectral measure.'
}
(root/'V174_VERIFICATION.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
print(json.dumps(result,indent=2,ensure_ascii=False))
