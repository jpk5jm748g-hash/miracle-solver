#!/usr/bin/env python3
"""R15: exact rational two-flux spectral-flow and local-code bridges.

Every published rational lower/upper bound is proven by fractions and
pre-existing pure-integer R04 and R14 certificates, which MUST be executed
separately. 66-dimensional ED below checks implementation only and is NEVER
used as the proof of a continuum flux interval or of a thermodynamic result.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import pi
import json
import numpy as np
from ed_fci import fock_hamiltonian
from certify_R12_spectral_filter import signed_translation
from certify_disorder_sharp import verify as verify_gaussian_tail

ROOT=Path(__file__).resolve().parent.parent
D=Q(50203,1000000)   # certified 99% Gaussian many-body width, d=12,N=2
SIGMA=Q(1,200)


def rational_proof():
    # Independent verification of the precise Gaussian union bound,
    # using a rational positive-term Taylor lower bound on exp.
    gaussian=verify_gaussian_tail(12,2,SIGMA,Q(1,100),D,Q(173,1000))
    zero_gap=Q(173,1000)
    pi_gap=Q(2,5)
    xcorridor=Q(1,50)
    # In the original seam gauge ||H(theta_x,y)-H(0,y)||<=3|theta_x|.
    gapzero=zero_gap-2*3*xcorridor
    gappi=pi_gap-2*3*xcorridor
    assert gapzero==Q(53,1000) and gappi==Q(7,25)
    assert gapzero>0 and gappi>0
    # The previously integer-certified X-even ranks are 1,2 at 0,pi.
    parity={'zero':{'+':1,'-':2},'pi':{'+':2,'-':1},
            'positive_parity_flow_0_pi':1,'positive_parity_flow_pi_2pi':-1}
    # Rank-3 non-Abelian curvature bound on a collar of pi flux.
    # ||Jx||<=3, ||Jy||<=2, rank=3.
    collar=Q(1,20)
    piclean=pi_gap-2*collar
    pidis=piclean-D
    current_coeff=2*3*3*2
    assert piclean==Q(3,10) and pidis==Q(249797,1000000)
    assert Q(current_coeff)/piclean**2==400
    assert Q(current_coeff)/pidis**2 < Q(577)
    # Local density trial-state amplitude at 3x2. The original
    # exact rational R14 witness proves > 3/20. The original 3x2
    # ground gap is >7/5 from [-24/5,-17/5] separation.
    origin_amp=Q(3,20)
    gamma=Q(7,5)
    localseam=Q(1,100)  # 2|theta_x|+3|theta_y|
    # Two-dimensional seam flux perturbation bound.
    err=3*localseam/(gamma-localseam) # 2sqrt(2) <= 3
    locallower=origin_amp-err
    assert locallower>Q(1,8)
    # Disorder has diameter D; subtract mid-spectrum scalar to get D/2 norm.
    pert=localseam+D/2
    local_dis_bound=origin_amp-3*pert/(gamma-pert)
    assert gamma-2*pert>0 and local_dis_bound>Q(1,16)
    # The local phi-flux bond (rank-one hopping matrix T_x) has ||dGamma(K)||<=1
    # on any fixed-N sector; ||H(phi)-H(0)||<=|phi|.
    phi=Q(1,1000)
    near_pinch=D+2*phi
    endzero=gapzero-near_pinch
    endpi=gappi-near_pinch
    assert endzero==Q(797,1000000) and endpi==Q(227797,1000000)
    assert endzero>0
    return {
      'provenance': 'R04 exact integer + R14 exact rational CAR, followed by elementary norm/variational bounds',
      'original_model': 'm=-1,U=2,V=1,N/(LxLy)=1/3, complete unprojected Fock space',
      'R15A_clean_two_flux_crossings':{
        'geometry':'2x3,N=2,phi=0,clean',
        'all_theta_x_abs_at_most':str(xcorridor),
        'rank3_gap_at_y_0_strict_lower':str(gapzero),
        'rank3_gap_at_y_pi_strict_lower':str(gappi),
        'sector_counts_rigorous_at_endpoints':parity,
        'conclusion':'for EVERY theta_x in [-1/50,1/50], at least one gap3=0 in each of (0,pi) and (pi,2pi); no uniqueness is asserted',
        'reason':'uniform-Peierls-gauge X commutation, transported integer parity multiplicity, projector rank continuity'},
      'R15B_clean_local_transition':{
        'geometry':'3x2,N=2,unique exact ground at origin',
        'all_2absx_plus_3absy_at_most':str(localseam),
        'origin_gap_strict_lower':str(gamma),
        'clean_ground_gap_strict_lower':str(gamma-2*localseam),
        'clean_one_orbital_density_twist_transition_strict_lower':'1/8',
        'rigorous_clean_lower_before_rounding':str(locallower),
        'gaussian_sigma':str(SIGMA),'gaussian_event_probability_at_least':'99/100',
        'disordered_ground_gap_strict_lower':str(gamma-2*pert),
        'disordered_local_transition_strict_lower':'1/16',
        'rigorous_disordered_lower_before_rounding':str(local_dis_bound),
        'caveat':'clean twist trial states exactly orthogonal by translation; disorder generally destroys their exact orthogonality'},
      'R15C_pi_flux_berry_collars':{
        'geometry':'2x3,N=2',
        'all_3absx_plus_2disty_pi_at_most':str(collar),
        'clean_gap3_strict_lower':str(piclean),
        'clean_abs_berry_curvature_strict_upper':'400',
        'disorder_gap3_strict_lower':str(pidis),
        'disorder_abs_berry_curvature_strict_upper':'577',
        'curvature_bound_expression':'2*q*||Jx||*||Jy||/(gap3)^2, q=3, Jx<=3, Jy<=2',
        'caveat':'contractible collar only, no integral Chern integer'},
      'R15D_three_phase_near_pinches':{
        'geometry':'2x3,N=2',
        'theta_x_abs_at_most':str(xcorridor),'phi_abs_at_most':str(phi),
        'same_gaussian_event_probability_at_least':'99/100',
        'two_half_flux_intervals_each_have_some_gap3_strict_upper':str(near_pinch),
        'zero_flux_endpoint_gap3_strict_lower':str(endzero),
        'pi_flux_endpoint_gap3_strict_lower':str(endpi),
        'caveat':'not exact degeneracy for disorder or local phi'},
      'Gaussian_certificate':gaussian,
      'three_original_thermodynamic_targets':'NOT CLOSED: uniform regular-aspect rank3 gap, full actual LTQO, global C_xy=1 & operational e^2/(3h)'}


def numerical_crosschecks():
    # Validate the exact uniform-gauge translation mechanism at nonzero flux.
    checks=[]
    for Lx,Ly in ((2,3),(3,2)):
        N=2;d=2*Lx*Ly
        for tx,ty in ((0.,0.),(.012,0.),(.02,0.),(.007,pi),(-.02,pi),(.001,.002)):
            H,states,_=fock_hamiltonian(Lx,Ly,N,2.,1.,theta_x=tx,theta_y=ty,return_aux=True)
            B=H.toarray()
            T=signed_translation(Lx,Ly,states)
            X=np.array([sum((j//2)%Lx for j in range(d) if (mask>>j)&1) for mask in states]);
            Y=np.array([sum((j//2)//Lx for j in range(d) if (mask>>j)&1) for mask in states]);
            gauge=np.exp(-1j*(tx*X/Lx+ty*Y/Ly))
            uniform=gauge[:,None]*B*gauge.conj()[None,:]
            translation_error=np.linalg.norm(T@uniform-uniform@T,ord='fro')
            assert translation_error<1.e-10,(Lx,Ly,tx,ty,translation_error)
            es,v=np.linalg.eigh(uniform)
            item={'Lx':Lx,'Ly':Ly,'theta_x':tx,'theta_y':ty,
                  'commutator_frobenius_diagnostic':float(translation_error),
                  'gap3_diagnostic':float(es[3]-es[2]),
                  'ground_gap_diagnostic':float(es[1]-es[0])}
            if Lx==2 and ty in (0.,pi) and abs(tx)<=.02:
                low=v[:,:3]
                rankp=float(np.real(np.trace(low.conj().T@((np.eye(len(states))+T)/2)@low)))
                expected=1 if ty==0. else 2
                assert abs(rankp-expected)<1.e-8,(tx,ty,rankp)
                item['plus_rank_first_three_diagnostic']=rankp
                assert es[3]-es[2] > (float(Q(53,1000)) if ty==0 else float(Q(7,25)))-1.e-8
            if Lx==3 and 2*abs(tx)+3*abs(ty)<=.01:
                omega=v[:,0]
                operator=np.diag([1. if (m&1) else 0. for m in states])
                twist=np.exp(2j*pi*X/Lx)
                amp=abs(np.vdot(omega,operator@(twist*omega)))
                assert amp>1/8
                item['local_twist_transition_diagnostic']=float(amp)
            checks.append(item)
    return checks

if __name__=='__main__':
    exact=rational_proof()
    diag=numerical_crosschecks()
    report={'date_KST':'2026-11-23','certificate_status':'PASS',
            'exact_rational_results':exact,
            'floating_diagnostics_only':diag,
            'warning':'All real-theta interval claims use analytic operator bounds and R04/R14 exact integer antecedents, NEVER numerical grid sampling.'}
    out=ROOT/'results/R15_robust_interfaces.json'
    out.write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n')
    print('PASS R15 exact fractional bounds, two-flux index, pi curvature and local transition')
    print('PASS',len(diag),'66-dimensional full-Fock gauge/translation/ED diagnostics')
    print(out)
