#!/usr/bin/env python3
"""R11: rigorous spectral-moment inequalities (algebra) checked against R09 Lindhard tables;
2PI functional derivative and screening-feedback diagnostics; no ab-initio materials inference.
"""
from pathlib import Path
import json,math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.constants import hbar, elementary_charge, physical_constants
B=Path(__file__).resolve().parent.parent
R=B/'results';F=B/'figures'
R.mkdir(exist_ok=True);F.mkdir(exist_ok=True)
source=json.loads((R/'r09_dynamic_ward.json').read_text())
ref=json.loads((R/'r09_static_screen.json').read_text())
nu=float(source['first_matsubara_eV']);Omega=.112;lam=5.2;NF=float(ref['NF_eV_inverse']);hop=.8
rows=[]
for row in source['finite_q']:
    qx,qy,qz=row['q_phys_rad']
    chi=float(row['chi_static']);C=float(row['f_sum_closed']);actual=float(row['chi_gap']);H=float(row['H'])
    W=4*hop*(abs(math.sin(2*qx))+abs(math.sin(qy/2))+abs(math.sin(qz/2)))
    LB=nu*nu*chi*chi/(nu*nu*chi+C) if chi>0 else 0.
    UB=chi-C/(nu*nu+W*W)
    # For q=0 C=0, both formulae give chi.
    assert LB-2e-10<=actual<=UB+2e-10, ('moment bracketing failed',row,LB,actual,UB)
    A=Omega*Omega+nu*nu
    g=lam*Omega*Omega*H/NF
    ratio_ub=A/(A+g*LB)
    ratio_lb=A/(A+g*UB)
    ratio_actual=A/(A+g*actual)
    assert ratio_lb-2e-10<=ratio_actual<=ratio_ub+2e-10
    assert abs(ratio_actual-row['dressed_over_reference'])<4e-11
    out={
        'q_grid_theta':row['q_theta_grid'],'q_physical_rad':row['q_phys_rad'],
        'max_transition_energy_eV':W,'static_chi':chi,'f_sum_C_eV_inverse_times_eV_squared':C,
        'delta_chi_moment_lower':LB,'delta_chi_lindhard':actual,'delta_chi_moment_upper':UB,
        'screened_to_Einstein_lower':ratio_lb,'screened_to_Einstein_exact_grid':ratio_actual,
        'screened_to_Einstein_upper':ratio_ub,
        'spectral_lower_tightness':LB/actual if actual else None,
        'log_sensitivity_phonon_to_delta_chi':-(1-ratio_actual)
    }
    rows.append(out)
# sharpness property tests: nonnegative measures of energies E in [0,W], many random distributions
rng=np.random.default_rng(20261011)
max_tol=0.0
for j in range(2500):
    n=int(rng.integers(2,90));E=rng.random(n)*rng.uniform(.05,9.6)
    p=rng.random(n);p/=p.sum();v=rng.uniform(.0001,20)
    u=rng.uniform(.005,2.0)
    chi0=v;C=chi0*np.sum(p*E**2)
    exact=chi0*np.sum(p*u*u/(E*E+u*u))
    L=u*u*chi0*chi0/(u*u*chi0+C)
    U=chi0-C/(u*u+E.max()**2)
    max_tol=max(max_tol,max(0,L-exact,exact-U))
    assert L-2e-13<=exact<=U+2e-13
# physical curvature diagnostic conditional on proton as ionic mass
m_u=physical_constants['atomic mass constant'][0]; omega_b=.9830347190723397/physical_constants['Planck constant over 2 pi in eV s'][0]
force=m_u*omega_b**2
softforce=m_u*(Omega/physical_constants['Planck constant over 2 pi in eV s'][0])**2
curv=dict(bare_scale_eV=.9830347190723397,soft_reference_eV=Omega,
           ionic_mass_assumption='one atomic mass unit, not a realized phonon eigenvector',
           conditional_bare_force_constant_N_per_m=force,
           conditional_soft_force_constant_N_per_m=softforce,
           curvature_ratio=force/softforce,
           caveat='0.983 eV is the unverified exploratory q-maximum R09/R10; do not claim a global continuum maximum or actual material force constant.')
output={
    'scope':'Exact inequalities for positive density-response spectral measure with transition energies bounded by W(q); numerical finite-mesh R09 verification',
    'T_K':300,'bosonic_nu1_eV':nu,
    'theorem':'nu^2*chi^2/(nu^2*chi+C) <= chi(q,0)-chi(q,i nu) <= chi-C/(nu^2+W(q)^2)',
    'transition_energy_upper_W_q_eV':'4*t*(|sin(2qx)|+|sin(qy/2)|+|sin(qz/2)|) for epsilon=-2t(cos(4kx)+cos ky+cos kz)',
    'sharpness':'Both optimal over positive measures on [0,W] with fixed zeroth and second moments; Jensen lower and endpoint chord upper.',
    'property_tests':2500,'property_test_max_violation':max_tol,
    'finite_q':rows,'ion_curvature_conditional':curv,
    'screening_feedback_scope':'Logarithmic sensitivity to polarization strength, not an electromagnetic vertex correction or a Meissner calculation.'
}
(R/'r11_moment_vertex.json').write_text(json.dumps(output,indent=2))
cut=[r for r in rows if r['q_grid_theta'][0]==0 and r['q_grid_theta'][2]==0]
cut.sort(key=lambda x:x['q_grid_theta'][1]);idx=[r['q_grid_theta'][1] for r in cut]
fig,ax=plt.subplots(figsize=(7.5,4.7));ax.fill_between(idx,[r['screened_to_Einstein_lower'] for r in cut],[r['screened_to_Einstein_upper'] for r in cut],alpha=.2,label='rigorous moment enclosure')
ax.plot(idx,[r['screened_to_Einstein_exact_grid'] for r in cut],'o-',label='R09 Lindhard evaluation')
ax.set_xlabel('Momentum shift along y (128-point reference grid)');ax.set_ylabel('Screened / Einstein phonon propagator')
ax.set_title('R11 two-sided spectral-moment enclosure at 300 K');ax.legend(loc='upper left');fig.tight_layout()
fig.savefig(F/'r11_screened_moment_enclosure.pdf');fig.savefig(F/'r11_screened_moment_enclosure.png',dpi=160);plt.close(fig)
print('q rows',len(rows),'property tests',2500,'max violation',max_tol)
for r in rows[:7]:
 print(r['q_grid_theta'], 'LB %.9f exact %.9f UB %.9f'%(r['screened_to_Einstein_lower'],r['screened_to_Einstein_exact_grid'],r['screened_to_Einstein_upper']))
print('conditional ion k=',force,'soft k=',softforce,'ratio=',force/softforce)
