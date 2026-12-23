#!/usr/bin/env python3
"""Exact-rational R3 certification of full finite-contrast Maxwell torque sign.

Every sign-deciding operation uses fractions.Fraction (integer arithmetic).
Material response is a specified passive Lorentz oscillator, not measured data.
Reference: the cumulative manuscript, R3 theorem.
"""
from __future__ import annotations
from fractions import Fraction as Q
from pathlib import Path
import argparse, json, math

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, default=None)
    args=p.parse_args()
    # All geometric inputs in micrometers; exact rational construction.
    d=Q(8); R=Q(1,2); a=Q(3,100); b=Q(3,200); rb=Q(3,50)
    chi=Q(1,200); T=300
    t=R/d
    g=d-R-a-rb
    assert g == Q(741,100)
    # Exact integral over centerline; I_k circle-moment identity.
    gamma=(1+2*t*t)/(1-t*t)**4
    assert gamma >1
    # Elliptical cross-section with positive tube Jacobian R+u cosphi-v sinphi.
    # Moments are exact after weighting with Jacobian.
    mu=max(a*a,b*b)/(4*R)
    variance=(a*a+b*b)/4+Q(3,5)*rb*rb
    E_geom=96*d**6*mu/(d-R)**7+336*d**6*variance/g**8
    # All-orders Maxwell self-dressing + round trip, n=0.
    r=(d/g)**6
    # q0 = pi*chi^2*R*a*b*rb^3/g^6, pi < 22/7.
    q0=Q(22,7)*chi**2*R*a*b*rb**3/g**6
    assert q0<Q(1,10**12)
    E_scatt=12*r*(6*chi+3*q0)
    # Physically exact SI kB and c and proven elementary upper for hbar.
    # z=2pi kBT g/(hbar c)>6 using pi>157/50, hbar<1.055e-34, c<3e8.
    kB=Q(1380649,10**29)   # exactly 1.380649e-23
    hbar_upper=Q(1055,10**37) # 1.055e-34
    c_upper=3*10**8
    pi_lower=Q(157,50)
    z_lower=2*pi_lower*kB*T*(g/Q(10**6))/(hbar_upper*c_upper)
    assert z_lower>6
    # exp(12)>160000 follows from strictly positive Taylor terms j=0..20.
    exp12_lower=sum((Q(12)**j)/math.factorial(j) for j in range(21))
    assert exp12_lower>160000
    # f(x)=e^-2x P(x) is decreasing x>0; P(6n)<=P(6)n^4.
    q=Q(1,160000)
    P6=6+12*6+10*6**2+4*6**3+2*6**4
    assert P6==3894
    n4_tail=q*(1+11*q+11*q*q+q**3)/(1-q)**5
    S_bound=P6*n4_tail
    # exact |torque_n| <= kBT*2q_n(1+chi)/(1-q_n), n>=1
    E_high=8*r*(1+chi)/(1-q0)*S_bound
    remainder=gamma-E_geom-E_scatt-E_high
    # A strict rational sign certificate with nonzero margin.
    assert remainder>Q(11,100), float(remainder)
    # A second rational certificate at lower finite susceptibility makes the
    # *guaranteed absolute* signal larger; this is a design-bound comparison,
    # not a claimed maximization of physical torque.
    chi_alt=Q(1,250)
    q0_alt=Q(22,7)*chi_alt**2*R*a*b*rb**3/g**6
    E_scatt_alt=12*r*(6*chi_alt+3*q0_alt)
    E_high_alt=8*r*(1+chi_alt)/(1-q0_alt)*S_bound
    remainder_alt=gamma-E_geom-E_scatt_alt-E_high_alt
    assert remainder_alt>Q(11,50),float(remainder_alt)
    # Experimental scale is *not* interval-certified; only relative sign.
    kb=1.380649e-23
    VA=2*math.pi**2*.5e-6*.03e-6*.015e-6
    VB=4*math.pi/3*(.06e-6)**3
    tau_ref=kb*T*float(chi)**2*VA*VB/(64*math.pi**2*(8e-6)**6)
    obj={
      'name':'R3 rigorous nonzero full all-orders Maxwell-Lifshitz torque at 8 micrometers',
      'date_KST':'2026-11-09',
      'description':'Exact rational certificate; geometry and passivity are explicit model assumptions, not measured device inputs.',
      'inputs':{'d_um':str(d),'R_um':str(R),'a_um':str(a),'b_um':str(b),'rb_um':str(rb),'chi':str(chi),'temperature_K':T},
      'certified_fractions':{k:str(v) for k,v in [
        ('gamma_exact_centerline',gamma),('director_offset_mean_upper_um',mu),
        ('director_offset_second_moment_um2',variance),('shape_error_upper',E_geom),
        ('q0_upper',q0),('scattering_error_upper',E_scatt),('z_lower',z_lower),
        ('exp12_positive_Taylor_lower',exp12_lower),('nonzero_Matsubara_upper',E_high),
        ('strict_margin',remainder)]},
      'alternative_chi_certificate':{'chi':'1/250','strict_margin_fraction':str(remainder_alt),'proven_margin_exceeds':'11/50'},
      'displayed_floats':{'gamma':float(gamma),'shape_error_upper':float(E_geom),
        'scattering_error_upper':float(E_scatt),'all_n_ge_1_upper':float(E_high),
        'strict_margin':float(remainder),'tau_ref_Nm':tau_ref,
        'proven_torque_lower_Nm':float(Q(11,100))*tau_ref,
        'alternative_chi_0p004_tau_ref_Nm':tau_ref*(float(chi_alt/chi)**2),
        'alternative_chi_0p004_lower_Nm':float(Q(11,50))*tau_ref*(float(chi_alt/chi)**2)},
      'claim': 'tau_plus(theta=0) > (11/100)*tau_ref > 0; tau_minus(theta=0)=-tau_plus(theta=0)',
      'proof_invariants':{
         'static_second_derivative_K_bound': '||D_v^2 K_0(r)|| <=24/r^5',
         'torque_kernel_first_derivative':'||D_v f|| <=24/r^7',
         'torque_kernel_second_derivative':'||D_v^2 f|| <=168/r^8',
         'centerline_ring_ratio':'Gamma=(1+2(R/d)^2)/(1-(R/d)^2)^4',
         'causal_response':'Lorentz oscillator f(i xi) in [0,1]',
         'full_Maxwell':'self-dressed Fredholm determinant, all internal rescatterings + inter-body round trips'},
      'not_claimed': ['actual fabricated device or detectable torque',
        'full T-matrix numerical eigenproblem', 'R1 chi=0.02 at d=2,4,6 micrometers exact all-orders sign',
        'topologically quantized/universal Casimir torque']}
    print('R3 certificate PASS (exact rational)')
    for k,v in obj['displayed_floats'].items():print(k, '%.15e'%v)
    print('All-orders result: chi=0.005 tau_plus > 11/100 * tau_ref > 0; tau_minus=-tau_plus')
    print('Alternative chi=0.004: tau_plus > 11/50 * tau_ref(chi=0.004)')
    if args.out:
        args.out.parent.mkdir(exist_ok=True,parents=True)
        args.out.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n')
if __name__=='__main__': main()
