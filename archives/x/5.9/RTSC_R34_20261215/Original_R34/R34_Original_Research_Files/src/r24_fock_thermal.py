#!/usr/bin/env python3
"""R24: full-Fock exact ground-state factorial-tail theorem (numerical constants),
and exact thermal Weyl displacement correlation and its imaginary-time second-order
transfer diagnostic. No BCS projection, material Tc or bulk Meissner claim.
"""
import json,math
from pathlib import Path
import numpy as np
from scipy.constants import Boltzmann,elementary_charge
import mpmath as mp
from scipy.linalg import expm
BASE=Path(__file__).resolve().parent.parent
R23=json.loads((BASE/'results/r23_pair_tunneling.json').read_text())['analytic']
G=float(R23['g_eV']); OM=float(R23['omega_eV']); S=float(R23['s']); DELTA=float(R23['intermediate_gap_eV'])
QN=(2*G/OM)**2

def fock_tail(m,Q=QN):
    return float(mp.exp(m*mp.log(Q)-mp.loggamma(m+1)))
def ground_upper(m,Q=QN):
    p=fock_tail(m,Q)
    return None if p>=1 else float(OM*m*p/(1-p))

def main():
    mp.mp.dps=60
    beta=mp.mpf(elementary_charge)/(mp.mpf(Boltzmann)*300)
    omega=mp.mpf(R23['omega_eV']); Delta=mp.mpf(R23['intermediate_gap_eV']); s=2*mp.mpf(R23['s'])
    nbar=1/mp.expm1(beta*omega)
    C0=lambda tau:mp.exp(-s*(1+mp.exp(-omega*tau)))
    Cbeta=lambda tau:mp.exp(-s*((nbar+1)*(1+mp.exp(-omega*tau))+nbar*(1+mp.exp(omega*tau))))
    J0=2*mp.quad(lambda t:mp.exp(-Delta*t)*C0(t),[0,1,5,20,60,mp.inf])
    Jb=2*mp.quad(lambda t:mp.exp(-Delta*t)*Cbeta(t),[0,beta/4,beta/2,3*beta/4,beta])
    # Analytic absolute difference upper, Delta > omega; all factors are positive.
    DIFF_BOUND=2*mp.exp(-s)*(s*nbar*(2/Delta+1/(Delta+omega)+1/(Delta-omega))+mp.exp(-Delta*beta)/Delta)
    results={
      'T_K':300,'omega_eV':OM,'g_eV':G,'S_single_hop':S,'s_thermal_displacement_norm_squared':float(s),'delta_eV':DELTA,
      'beta_eV_inv':float(beta),'free_phonon_Bose_occupation':float(nbar),
      'J0_all_virtual_per_t2_eV_inv':float(J0),'Jbeta_all_virtual_thermal_trace_per_t2_eV_inv':float(Jb),
      'Jbeta_over_J0':float(Jb/J0),'absolute_J0_minus_Jbeta_per_t2_eV_inv':float(J0-Jb),
      'absolute_difference_analytic_upper_per_t2_eV_inv':float(DIFF_BOUND),
      'N_fock_Q_upper_for_2electron_sector':QN,
      'fock_tail_list':[{'M':m,'P_N_ge_M_upper':fock_tail(m),'ground_energy_galerkin_error_eV_upper':ground_upper(m)} for m in [6,8,10,11,12,15,18,20,24,28,32,40]],
      'ground_tail_scope':'Untruncated exact zero-temperature ground state of R23 Hamiltonian, fixed N_up=N_down=1; bound is not a finite-T Gibbs cutoff estimate.',
      'thermal_trace_scope':'Exact isolated free-optical-phonon finite-temperature Weyl correlation in Lang-Firsov t^2 kernel, NOT full finite-hopping interacting Gibbs response.'
    }
    # Weyl Fock matrix trace cross check for 0, beta/4, beta/2, beta.
    a=math.sqrt(float(s)); D=50
    b=np.diag(np.sqrt(np.arange(1,D)),1); bd=b.T
    disp=expm(a*(bd-b))
    E=np.arange(D)*OM
    Z=sum(np.exp(-float(beta)*E))
    checks=[]
    for u in [0,.25,.5,.75,1.]:
      tau=u*float(beta)
      # Tr[e^{-(beta-tau)H} D e^{-tau H} D ] / Z
      left=np.exp(-(float(beta)-tau)*E)
      right=np.exp(-tau*E)
      val=np.einsum('n,nm,m,mn->',left,disp,right,disp)/Z
      theo=float(Cbeta(mp.mpf(u)*beta))
      checks.append({'tau_div_beta':u,'matrix_trace':float(val),'closed_form':theo,'absolute_error':abs(float(val)-theo)})
    results['thermal_Weyl_matrix_checks']=checks
    assert abs(float(J0)-float(R23['J_per_t2_eV_inv']))<3e-12
    assert 0 < float(Jb) < float(J0)
    assert float(J0-Jb) < float(DIFF_BOUND)
    assert max(x['absolute_error'] for x in checks)<3e-12
    # Compare cutoffs and exact Galerkin sequence in existing results (not formally certified numerical inputs)
    A=json.loads((BASE/'results/r23_3d_unprojected_cluster.json').read_text())
    ar=A['boson_total_cutoff_variation']
    assert all(ar[k]['ground_energy_eV']>ar[k+1]['ground_energy_eV'] for k in range(len(ar)-1))
    results['R23_galerkin_energy_sequence_eV']=[v['ground_energy_eV'] for v in ar]
    path=BASE/'results/r24_fock_thermal.json';path.write_text(json.dumps(results,indent=2))
    print('R24 theorem constants: Q', QN, 'J0',float(J0),'Jbeta',float(Jb),'ratio',float(Jb/J0))
    print('exact Weyl thermal matrix residual',max(x['absolute_error'] for x in checks))
    print('analytic bound',float(DIFF_BOUND),'actual difference',float(J0-Jb))
    for m in [12,15,18,20,24,28,32]:print('M',m,'tail',fock_tail(m),'ground energy error upper',ground_upper(m))
if __name__=='__main__':main()
