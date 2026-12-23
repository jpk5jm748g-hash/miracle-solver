#!/usr/bin/env python3
"""R6: exactly rational full-3D curved-torus shell-localization certificate.

The continuum theorem is proved in paper.tex.  This script establishes every
numerical threshold using Fraction and partial exponential series with positive
rational terms.  Double precision is used only for display/plots, not proofs.
"""
from __future__ import annotations
import json
from fractions import Fraction as F
from math import factorial
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent

def fr(v: F) -> str:
    return str(v.numerator) if v.denominator==1 else f'{v.numerator}/{v.denominator}'

def exp_lower(x: F, degree:int)->F:
    assert x>=0
    return sum((x**n / factorial(n) for n in range(degree+1)), F(0))

def compute():
    R=F(2); a=F(1,2); h=F(1,4); b=a-h
    lam=mu=F(10**9); rho=F(1000)
    V0=F(10**14)       # foundation bulk modulus [N/m^4]
    eps=F(1,50); ell=F(3,20); gamma=F(90)
    C=2*mu+lam
    # Upper bound pi <= 22/7 is exact and strict.
    U=(lam+3*mu)/(2*rho)*(a/b)*(F(22,7)**2)/(h**2) + mu/(4*rho*R*(R-a))
    delta=V0-rho*U
    assert delta>0
    # C_Z bounds on event max|Z_j|<=5; 12 Gaussian latents, |B_j|<=1/12, a=1/500.
    gmax=F(100,99)
    delta_g=V0-rho*gmax*U
    Cg=gmax*C
    assert delta_g>0
    assert 4*Cg*gamma**2 < delta_g  # Agmon admissibility, even under Gaussian tolerance.
    pref=4*Cg/(delta_g*eps**2)
    assert pref < F(1,3)
    # exp(2*gamma*(ell-eps)) = exp(117/5); lower using 27-term Taylor series
    exponent=2*gamma*(ell-eps)
    assert exponent == F(117,5)
    exp_l=exp_lower(exponent,27)
    assert exp_l > F(10**11,9)
    tail_upper=pref / exp_l
    assert tail_upper < F(3,10**11), (tail_upper, F(3,10**11))
    # P(E) >= 1 - 24e^(-25/2) > 0.9999 using 17-degree exponential polynomial.
    probexp=exp_lower(F(25,2),17)
    assert probexp > 240000
    prob_lower=F(1)-F(24)/probexp
    assert prob_lower>F(9999,10000)
    # Base deterministic certificate (stronger than Gaussian-uniform one).
    assert 4*C*gamma**2<delta
    basepref=4*C/(delta*eps**2)
    basetail=basepref/exp_l
    assert basetail<F(3,10**11)
    return {'status':'CLOSED exact-rational synthetic continuum parameter certificate',
            'geometry':{'R_m':fr(R),'a_m':fr(a),'h_m':fr(h),'b_m':fr(b),'ell_m':fr(ell),'epsilon_m':fr(eps),'gamma_inverse_m':fr(gamma)},
            'parameters':{'lambda_Pa':fr(lam),'mu_Pa':fr(mu),'rho_kg_m3':fr(rho),'core_foundation_N_per_m4':fr(V0)},
            'eigenvalue_upper_s_minus2_exact':fr(U),
            'eigenvalue_upper_s_minus2_display':float(U),
            'base_barrier_N_per_m4_exact':fr(delta),
            'gaussian_barrier_N_per_m4_exact':fr(delta_g),
            'gaussian_Cmax_Pa_exact':fr(Cg),
            'agmon_gamma_check_margin_N_per_m4_exact':fr(delta_g-4*Cg*gamma**2),
            'gaussian_prefactor_exact':fr(pref),
            'gaussian_prefactor_display':float(pref),
            'exponential_lower_27_term_exact':fr(exp_l),
            'exponent_exact':fr(exponent),
            'gaussian_uniform_deep_mass_fraction_upper_exact':fr(tail_upper),
            'gaussian_uniform_deep_mass_fraction_upper_display':float(tail_upper),
            'clean_deep_mass_fraction_upper_display':float(basetail),
            'claimed_simple_fraction_bound':'3/100000000000',
            'gaussian_event_probability_lower_exact':fr(prob_lower),
            'gaussian_event_probability_lower_display':float(prob_lower),
            'gaussian_event_definition':'max_j |Z_j| <= 5, j=1..12; full two-channel strain tensors may break exchange symmetry',
            'guarantee':'ground state and each selected odd-sector eigenfunction with eigenvalue <= 100/99 times analytic trial bound, on Gaussian event',
            'limitations':['no physical coating stiffness measurements','no certified smooth-domain finite-element error','no realized finite-thickness Möbius connector','no measured open-port scattering']}

if __name__=='__main__':
    d=compute()
    (ROOT/'results'/'r6_exact_shell_certificate.json').write_text(json.dumps(d,indent=2)+'\n')
    print(json.dumps(d,indent=2))
