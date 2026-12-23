#!/usr/bin/env python3
"""R25: 300 K exact Gibbs-to-Gibbs(PHP) cutoff certificate.

All proof inputs are extracted from the actual R23 three-dimensional two-channel
Gaussian-T3-Mobius electron-ion Hamiltonian. Bounds are analytic; evaluating
large hypothetical cutoffs does NOT mean diagonalizing those huge matrices.
"""
import math, json
from pathlib import Path
import numpy as np
from scipy.constants import Boltzmann, elementary_charge
from scipy.optimize import minimize_scalar
from r23_mobius_3d_cluster import electronic, G, OMEGA, NC, NE, NO
ROOT=Path(__file__).resolve().parent.parent
THETA=Boltzmann*300/elementary_charge
BETA=1/THETA

def entropy2(p):
    if p<=0:return 0.
    if p>=1:return 0.
    return -p*math.log(p)-(1-p)*math.log1p(-p)

def main():
    he, rho=electronic(0.)
    diag=np.real(he.diagonal())
    offrows=np.asarray(abs(he).sum(axis=1)).ravel()-np.abs(diag)
    ce=float(np.max(-diag+offrows))
    htrial=float(np.min(diag))
    aR=G*np.max(abs(rho),axis=0)
    alpha2=float(np.sum((aR/OMEGA)**2))
    apref=float(np.sum(aR**2)/OMEGA)
    # True coupling-column operator, not sum of per-site suprema.
    atrue=float(G*np.sqrt(np.max(np.sum(rho**2,axis=1))))
    # Conservative, rigorous exact Gibbs mean bound already proved in R24.
    nstar=22.
    q=math.exp(-BETA*OMEGA)
    base=math.log(NE)+BETA*(ce+htrial+apref)
    def logtail(s,m):
        z=math.exp(s)
        return base+NC*(math.log1p(-q)-math.log1p(-q*z)) + alpha2*(z-1)*(1-q)/(1-q*z)-m*s
    def optimized(m):
        sol=minimize_scalar(lambda s:logtail(s,m), bounds=(1e-10,BETA*OMEGA-1e-5),method='bounded',options={'xatol':1e-10})
        # no numerical overclaim: upper bound uses bound evaluated at a decimal seed
        s=float(round(sol.x,7))
        return {'m':m,'s':s,'z':math.exp(s),'log_prob_upper':logtail(s,m)}
    delta=.5
    om_eff=(1-delta)*OMEGA
    cquad=atrue**2/(delta*OMEGA)
    threshold_cont=2*(ce+htrial+cquad+THETA*(math.log(NE)-NC*math.log1p(-math.exp(-om_eff/(2*THETA)))))/om_eff
    threshold=math.ceil(threshold_cont)
    records=[]
    for m in (128,256,384,448,480,512,576,640):
        w=optimized(m); wm=optimized(m-1)
        def pbound(rec,n):
            log_exp=rec['log_prob_upper']
            return min(1.,nstar/n,math.exp(log_exp) if log_exp>-745 else 0.)
        bm=pbound(w,m);bprev=pbound(wm,m-1)
        cross=2*atrue*math.sqrt(m*bprev*bm)
        freeerror=(cross+THETA*entropy2(min(bm,.5))) if m>=threshold else None
        trace_error=min(2.,math.sqrt(2*freeerror/THETA)) if freeerror is not None else None
        records.append({**w,'p_beta_N_ge_m_upper':bm,'cross_boundary_eV_upper':cross,
                        'free_energy_gap_eV_upper':freeerror,'trace_norm_upper':trace_error,
                        'hypothetical_total_boson_cutoff_not_executed':True})
    data={'T_K':300,'kBT_eV':THETA,'beta_eV_inverse':BETA,'bare_omega_eV':OMEGA,'bare_g_eV':G,
          'electronic_dim':NE,'orbital_count':NO,'volume_cells':NC,'htrial_eV':htrial,
          'electron_metzler_row_bound_ce_eV':ce,'local_coupling_suprema_eV':aR.tolist(),
          'sum_alpha_r_squared':alpha2,'sum_a_r_squared_over_omega_eV':apref,
          'sharp_joint_coupling_norm_upper_a_eV':atrue,
          'known_untruncated_mean_phonon_upper':nstar,'chosen_delta':delta,
          'tail_FQ_above_Fcut_analytic_minimum_m':threshold,'tail_threshold_unrounded':threshold_cont,
          'thermal_Chernoff_and_free_energy_records':records,
          'scope':'Exact 300 K full Gibbs vs Gibbs of TOTAL boson cutoff for fixed-size R23 model. Rigorous paper inequalities given finite-volume operator and constant bounds; floating-point printed evaluation is not directed-rounded. These huge cutoffs were not diagonalized. No superconducting phase established.'}
    (ROOT/'results/r25_gibbs_certificate.json').write_text(json.dumps(data,indent=2))
    assert 0 < atrue<=np.linalg.norm(aR)+1e-10
    assert 50<=threshold<=300
    assert records[5]['log_prob_upper'] < -200
    assert records[5]['free_energy_gap_eV_upper'] < 1e-100
    print('R25_GIBBS_THEOREM_NUMERICAL_CHECK', 'ce',ce,'atrue',atrue,'threshold',threshold)
    for r in records:print(r['m'],'logtail',round(r['log_prob_upper'],6),'Fgap_upper',r['free_energy_gap_eV_upper'])
if __name__=='__main__':main()
