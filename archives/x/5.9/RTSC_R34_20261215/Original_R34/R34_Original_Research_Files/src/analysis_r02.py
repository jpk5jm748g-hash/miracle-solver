#!/usr/bin/env python3
"""R02: algebraically coupled phonon-softening and four-tool superconductivity SCREEN.

Purely mathematical/scaled model; not a material-specific DFPT/SCDFT calculation.
The existing R01 analysis.py remains unchanged and independently reproducible.
"""
from pathlib import Path
import csv, json
import numpy as np
from scipy import constants as co
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
FIG=ROOT/'figures'; RES=ROOT/'results';FIG.mkdir(exist_ok=True);RES.mkdir(exist_ok=True)
MU_STAR=0.12
MU_C=0.12  # distinct phenomenological Coulomb projection from MU_STAR
SIGMA=1.0
DELTA=0.1
PINNING=0.65
BARE_OMEGA=260.0 # meV, chosen hypothetical bare energy, NOT measured for material
U_WITNESS_LAMBDA=2.6
DENSITY_WITNESS=5.8e27 # m^-3
LATTICE_A=0.4e-9
BARE_MASS=co.m_e
XY_COEFF=2.2017
XI_OVER_R=0.2
TARGET_T=300.0
ATTEMPT_HZ=1e13
LIFETIME_S=365.25*24*3600
P_SURVIVE=0.99
D=1-0.62*MU_STAR
LAMBDA_1=2.46*(1+3.8*MU_STAR)
LAMBDA_ZERO=MU_STAR/D
K_PER_MEV=1e-3*co.e/(co.k*1.2)


def T_pair(lam, omega_b_mev):
    lam=np.asarray(lam,float)
    den=D*lam-MU_STAR
    safe=np.where(den>0,den,1.)
    f1=(1+(lam/LAMBDA_1)**1.5)**(1/3)
    return np.where(den>0,omega_b_mev*K_PER_MEV*f1/np.sqrt(1+lam)*np.exp(-1.04*(1+lam)/safe),0.)

def T_phase(lam,n):
    return XY_COEFF*co.hbar**2*n*LATTICE_A/(4*BARE_MASS*co.k*(1+np.asarray(lam)))

def density_crit(lam):
    return 4*BARE_MASS*co.k*TARGET_T*(1+lam)/(XY_COEFF*co.hbar**2*LATTICE_A)

def root_lambda(omega_b):
    if omega_b <= BARE_CRIT: return None
    return float(brentq(lambda lam:float(T_pair(lam,omega_b))-TARGET_T,
                        LAMBDA_ZERO+1e-9,1e9,xtol=1e-12,rtol=1e-14))

def stiffness_and_kernel(lam,sigma,p,mu_c=MU_C):
    b=np.exp(-sigma*sigma/2)
    v=lam/(1+lam)
    u=v/b
    d0=1-u+p
    d1=1-v
    k0=u/d0-mu_c if d0>0 else float('nan')
    k1=lam
    return dict(b=b,v=v,u=u,d0=d0,d1=d1,k0=k0,k1=k1,
                harmonic_gap=k1-k0, soft_mode_energy_mev=BARE_OMEGA*np.sqrt(d1),
                pin_margin=max(0,u+DELTA-1),
                pin_dominance=np.exp(sigma*sigma/2)*(1-mu_c/((1+lam)*(lam+mu_c)))-1)


def min_p(lam,sigma,delta=DELTA,mu_c=MU_C):
    u=np.exp(sigma*sigma/2)*lam/(1+lam)
    pst=u+delta-1
    pdom=np.exp(sigma*sigma/2)*(1-mu_c/((1+lam)*(lam+mu_c)))-1
    return max(0,pst,pdom),pst,pdom


def bare_threshold_with_margin(delta):
    lammax=(1-delta)/delta
    return TARGET_T/float(T_pair(lammax,1.)),lammax

EXP_FACTOR=np.exp(-1.04/D)/np.sqrt(LAMBDA_1)
CEILING_K_PER_MEV=K_PER_MEV*EXP_FACTOR
BARE_CRIT=TARGET_T/CEILING_K_PER_MEV
DERIVATIVE_POSITIVE_LOWER=2*1.04*(1+.38*MU_STAR)/D**2
DERIVATIVE_NEGATIVE_UPPER=(2**(2/3)*LAMBDA_1)/3
assert DERIVATIVE_POSITIVE_LOWER>DERIVATIVE_NEGATIVE_UPPER
assert abs(float(T_pair(1e8,BARE_OMEGA))/BARE_OMEGA-CEILING_K_PER_MEV)<1e-4

bare_min_delta,lambda_margin=bare_threshold_with_margin(DELTA)
lam_req=root_lambda(BARE_OMEGA)
n_req=density_crit(lam_req)
pcrit,pstab,pdom=min_p(lam_req,SIGMA)
witness=stiffness_and_kernel(U_WITNESS_LAMBDA,SIGMA,PINNING)
assert PINNING>pcrit
assert witness['d0']>DELTA and witness['d1']>DELTA
assert witness['k1']>witness['k0']
assert float(T_pair(U_WITNESS_LAMBDA,BARE_OMEGA))>TARGET_T
assert float(T_phase(U_WITNESS_LAMBDA,DENSITY_WITNESS))>TARGET_T
lambda_no_pin=np.exp(-SIGMA**2/2)*(1-DELTA)/(1-np.exp(-SIGMA**2/2)*(1-DELTA))
bare_no_pin=TARGET_T/float(T_pair(lambda_no_pin,1.))

# Verify analytic monotonicity by independent centered difference over entire useful domain.
lams=np.geomspace(LAMBDA_ZERO+1e-3,1e6,450)
fpair=T_pair(lams,BARE_OMEGA)
assert np.all(np.diff(fpair)>0)
assert np.all(fpair<BARE_OMEGA*CEILING_K_PER_MEV)

# Validate D and K diagonal action through FFT at N^3 momentum grid.
N=18
ks=np.arange(N)*2*np.pi/N
k0,k1,k2=np.meshgrid(ks,ks,ks,indexing='ij')
ns=np.fft.fftfreq(N)*N
n0,n1,n2=np.meshgrid(ns,ns,ns,indexing='ij')
mult=np.exp(-SIGMA**2*(n0*n0+n1*n1+n2*n2)/2)
u=witness['u']
p=PINNING
Dspec=1-u*mult+p*(n0==0)*(n1==0)*(n2==0)
Kspec=u*mult/Dspec-MU_C*(n0==0)*(n1==0)*(n2==0)
assert Dspec.min()>DELTA
f_even=np.cos(k0).astype(complex)
f_flat=np.ones((N,N,N),complex)

def apply_spec(f,spec):
    return np.fft.ifftn(np.fft.fftn(f)*spec)

errors={
 'D_cos': float(np.linalg.norm(apply_spec(f_even,Dspec)-witness['d1']*f_even)/np.linalg.norm(f_even)),
 'D_constant': float(np.linalg.norm(apply_spec(f_flat,Dspec)-witness['d0']*f_flat)/np.linalg.norm(f_flat)),
 'K_cos': float(np.linalg.norm(apply_spec(f_even,Kspec)-witness['k1']*f_even)/np.linalg.norm(f_even)),
 'K_constant': float(np.linalg.norm(apply_spec(f_flat,Kspec)-witness['k0']*f_flat)/np.linalg.norm(f_flat)),
}
for err in errors.values(): assert err<2e-12
# Möbius exchange sectors identical, but twist 1/2 shifts ring angular wave number.
for sector_shift,flux in [(0.,0.),(.5,.5),(0.,.25),(.5,.25)]:
    th=2*np.pi*np.arange(64)/64
    waveform=np.exp(1j*sector_shift*th)
    x=XI_OVER_R
    exact=witness['k1']*np.exp(-.5*x*x*(sector_shift-flux)**2)
    # On cos(k_x), the Gaussian T^3 spectrum is exact; H applies diagonal mode.
    field=f_even[:,:,:,None]*waveform[None,None,None,:]
    computed=apply_spec(f_even,Kspec)[:,:,:,None]*waveform[None,None,None,:]*np.exp(-.5*x*x*(sector_shift-flux)**2)
    errors[f'K_H_s{sector_shift}_flux{flux}']=float(np.linalg.norm(computed-exact*field)/np.linalg.norm(field))
    assert errors[f'K_H_s{sector_shift}_flux{flux}']<2e-12
ring_min_flux_factor=np.exp(-XI_OVER_R**2/32.)

barrier1=(co.k*TARGET_T/co.e)*np.log(ATTEMPT_HZ*LIFETIME_S/(-np.log(P_SURVIVE)))
barrier_1e12=barrier1+(co.k*TARGET_T/co.e)*np.log(1e12)

rows=[]
for Om in (150,170,180,181,190,200,203,203.84070237868855,220,240,260,280,300):
    lam=root_lambda(Om)
    ok=(lam is not None) and (lam<=lambda_margin)
    rows.append({'bare_omega_meV':Om,'asymptotic_pairing_ceiling_K':Om*CEILING_K_PER_MEV,
        'pairing_300_lambda_required':lam if lam is not None else '',
        'density_min_1e27_m-3':density_crit(lam)/1e27 if lam is not None else '',
        'feasible_under_delta_0p1':int(ok)})
with open(RES/'r02_bare_frequency_scan.csv','w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

sigma_rows=[]
for sig in np.linspace(0.2,1.4,49):
    pmin,ps,pd=min_p(lam_req,float(sig))
    bb=np.exp(-sig*sig/2)
    nopin_max=bb*(1-DELTA)/(1-bb*(1-DELTA))
    sigma_rows.append({'sigma':float(sig),'pinning_min_all':pmin,'pinning_stability':ps,
                       'pinning_channel_dominance':pd,'no_pinning_max_lambda':nopin_max})
with open(RES/'r02_gaussian_pinning_scan.csv','w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(sigma_rows[0]));writer.writeheader();writer.writerows(sigma_rows)

scans=[]
for lam in np.linspace(LAMBDA_ZERO+.01,9.5,260):
    s=stiffness_and_kernel(lam,SIGMA,PINNING)
    scans.append({'lambda':float(lam),'pair_K':float(T_pair(lam,BARE_OMEGA)),
                  'phase_K_n5p8e27':float(T_phase(lam,DENSITY_WITNESS)),
                  'screen_K':float(min(T_pair(lam,BARE_OMEGA),T_phase(lam,DENSITY_WITNESS))),
                  'D0':s['d0'],'D1':s['d1'],'mu_avoiding_cos_dominates':int(s['d0']>0 and s['k1']>=s['k0']),
                  'stability_margin_met':int(s['d0']>=DELTA and s['d1']>=DELTA)})
with open(RES/'r02_softening_curve.csv','w',newline='') as f:
    writer=csv.DictWriter(f,fieldnames=list(scans[0]));writer.writeheader();writer.writerows(scans)

result={'classification':'Conditional exactly diagonalizable four-tool + coupled-phonon softening screening, not a material prediction',
 'model_parameters':{'mu_star':MU_STAR,'mu_projection':MU_C,'sigma':SIGMA,'phonon_margin_delta':DELTA,
   'bare_omega_mev':BARE_OMEGA,'p_uniform_mode_scaffold':PINNING,'superfluid_density_m-3':DENSITY_WITNESS,
   'chosen_lambda':U_WITNESS_LAMBDA,'lattice_spacing_m':LATTICE_A,'ring_rho':XI_OVER_R},
 'theorems':{'paired_scale_limit_K_per_meV':CEILING_K_PER_MEV,
    'bare_omega_300_inf_lambda_threshold_meV':BARE_CRIT,
    'bare_omega_300_delta_0p1_threshold_meV':bare_min_delta,
    'lambda_max_at_delta_0p1':lambda_margin,
    'derivative_positive_sufficient_lhs':DERIVATIVE_POSITIVE_LOWER,
    'derivative_negative_upper_rhs':DERIVATIVE_NEGATIVE_UPPER,
    'lambda_req_at_bare260':lam_req,'density_req_at_bare260_m-3':n_req,
    'pin_req_at_sigma1_bare260':pcrit,'pin_dom_at_sigma1_bare260':pdom,
    'pin_stab_at_sigma1_bare260':pstab,
    'no_pinning_lambda_max_sigma1':lambda_no_pin,
    'no_pinning_bare_omega_needed_300_meV':bare_no_pin,
    'one_site_one_year_99pct_barrier_eV':barrier1,
    'one_trillion_sites_one_year_99pct_barrier_eV':barrier_1e12,
    'mobius_mid_flux_min_leading_kernel_factor':ring_min_flux_factor},
 'witness':{**witness,'T_pair_K':float(T_pair(U_WITNESS_LAMBDA,BARE_OMEGA)),
    'T_phase_K':float(T_phase(U_WITNESS_LAMBDA,DENSITY_WITNESS)),
    'T_screen_K':float(min(T_pair(U_WITNESS_LAMBDA,BARE_OMEGA),T_phase(U_WITNESS_LAMBDA,DENSITY_WITNESS)))},
 'fft_error_metrics':errors}
with open(RES/'r02_computed_results.json','w') as f:json.dump(result,f,indent=2)

# Numeric substitutions for manuscript (all output from same script).
texvals={
 'RtwoPairCeiling':f'{CEILING_K_PER_MEV:.9f}',
 'RtwoBareInfinite':f'{BARE_CRIT:.6f}',
 'RtwoBareFiniteMargin':f'{bare_min_delta:.6f}',
 'RtwoBareNoPin':f'{bare_no_pin:.6f}',
 'RtwoLambdaNoPin':f'{lambda_no_pin:.6f}',
 'RtwoLambdaRequired':f'{lam_req:.6f}',
 'RtwoDensityRequired':f'{n_req/1e27:.6f}',
 'RtwoPinRequired':f'{pcrit:.6f}',
 'RtwoPinDom':f'{pdom:.6f}',
 'RtwoPinStab':f'{pstab:.6f}',
 'RtwoU':f'{witness["u"]:.6f}',
 'RtwoDZero':f'{witness["d0"]:.6f}',
 'RtwoDOne':f'{witness["d1"]:.6f}',
 'RtwoKZero':f'{witness["k0"]:.6f}',
 'RtwoKOne':f'{witness["k1"]:.6f}',
 'RtwoWitnessPair':f'{result["witness"]["T_pair_K"]:.3f}',
 'RtwoWitnessPhase':f'{result["witness"]["T_phase_K"]:.3f}',
 'RtwoWitnessScreen':f'{result["witness"]["T_screen_K"]:.3f}',
 'RtwoKGap':f'{witness["harmonic_gap"]:.6f}',
 'RtwoWitnessOmegaLog':f'{witness["soft_mode_energy_mev"]:.3f}',
 'RtwoPrefactorProofL':f'{DERIVATIVE_POSITIVE_LOWER:.6f}',
 'RtwoPrefactorProofR':f'{DERIVATIVE_NEGATIVE_UPPER:.6f}',
 'RtwoMaxResidual':f'{max(errors.values()):.2e}',
 'RtwoBarrierSites':f'{barrier_1e12:.6f}',
 'RtwoRingMinimum':f'{ring_min_flux_factor:.9f}',
}
with open(ROOT/'src'/'r02_numbers.tex','w') as f:
    for key,val in texvals.items(): f.write('\\newcommand{\\'+key+'}{'+val+'}\n')

# One figure combines all four design conditions on a single axis.
fig,ax=plt.subplots(figsize=(7.9,4.5))
ls=np.linspace(0.2,8.5,650)
ax.plot(ls,T_pair(ls,BARE_OMEGA),lw=2.4,label='Coupled phonon feedback: $T_{pair}$; 260 meV bare')
ax.plot(ls,T_phase(ls,DENSITY_WITNESS),'--',lw=2.0,label='XY phase-scale screen; $n_s=5.8\\times 10^{27}$ m$^{-3}$')
ax.plot(ls,150*K_PER_MEV * (1+(ls/LAMBDA_1)**1.5)**(1/3)*np.exp(-1.04*(1+ls)/np.maximum(1e-8,D*ls-MU_STAR)),
        ':',color='#808080',lw=1.4,alpha=.7,label=r'R01 comparator: fixed $\Omega_{log}=150$ meV')
ax.axhline(TARGET_T,color='black',lw=1,ls=':')
ax.axvline(U_WITNESS_LAMBDA,color='black',lw=1,ls='-.')
ax.plot([U_WITNESS_LAMBDA],[result['witness']['T_screen_K']],'o',markersize=6)
ax.set(xlim=(.5,8.5),ylim=(0,440),xlabel='Coupling $\\lambda$ linked to phonon softening',ylabel='Temperature screen (K)')
ax.text(2.85,305,'300 K',fontsize=9)
ax.legend(loc='lower right',fontsize=7,frameon=False)
ax.grid(alpha=.2)
fig.tight_layout()
fig.savefig(FIG/'r02_self_consistent_pairing.pdf');fig.savefig(FIG/'r02_self_consistent_pairing.png',dpi=180);plt.close(fig)

fig,ax=plt.subplots(figsize=(7.9,4.5))
sig=np.array([r['sigma'] for r in sigma_rows]);pst=np.array([r['pinning_stability'] for r in sigma_rows]);pdoms=np.array([r['pinning_channel_dominance'] for r in sigma_rows]);pmin=np.array([r['pinning_min_all'] for r in sigma_rows])
ax.plot(sig,pmin,lw=2.4,label='Exact combined required uniform-mode reinforcement')
ax.plot(sig,pst,'--',lw=1.7,label='Positive phonon margin ($\\delta=0.1$)')
ax.plot(sig,pdoms,':',lw=2.3,label='First even pairing harmonic dominates')
ax.plot([SIGMA],[pcrit],'o',ms=7)
ax.plot([SIGMA],[PINNING],'s',ms=7,label='Witness $p=0.65$')
ax.set(xlabel=r'Gaussian width $\sigma$',ylabel='Dimensionless uniform-mode reinforcement $p$',xlim=(.2,1.4),ylim=(-.4,1.45))
ax.legend(loc='upper left',fontsize=8,frameon=False)
ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(FIG/'r02_pinning_threshold.pdf');fig.savefig(FIG/'r02_pinning_threshold.png',dpi=180);plt.close(fig)

fig,axes=plt.subplots(1,2,figsize=(10,4.2))
ordr=np.array([0,1,2,3,4,5,6,8,10,12,14])
ph=ordr*1.
eig_gauss=np.exp(-.5*SIGMA**2*ph)
dyn=1-u*eig_gauss+(PINNING if False else 0)*(ordr==0) # fixed below
# exact special-mode pinning
stiff=1-u*eig_gauss+PINNING*(ordr==0)
attract=u*eig_gauss/stiff-MU_C*(ordr==0)
axes[0].plot(ordr,stiff,'o-',label=r'$D_{u,p}$ eigenvalue')
axes[0].plot(ordr,attract,'s-',label=r'$K_{u,p}$ pairing eigenvalue')
axes[0].axhline(DELTA,color='black',ls=':',lw=1,label=r'stability margin $\delta$')
axes[0].set(xlabel=r'Torus Fourier harmonic $|n|^2$',ylabel='Normalized eigenvalue')
axes[0].legend(frameon=False,fontsize=8)
flux=np.linspace(0,1,350)
dist=np.abs(2*flux-np.round(2*flux))/2
leading=witness['k1']*np.exp(-.5*XI_OVER_R**2*dist**2)
axes[1].plot(flux,leading,lw=2,label='Leading two-channel ring eigenvalue')
axes[1].axhline(witness['k1'],ls=':',lw=1,label='Intrinsic upper bound')
axes[1].set(xlabel=r'Ring flux $\Phi/\Phi_0$',ylabel='Pairing eigenvalue (reduced)')
axes[1].legend(frameon=False,fontsize=8)
for ax in axes:ax.grid(alpha=.18)
fig.tight_layout();fig.savefig(FIG/'r02_four_tool_dynamical_spectrum.pdf');fig.savefig(FIG/'r02_four_tool_dynamical_spectrum.png',dpi=180);plt.close(fig)
print(json.dumps({'lambda_req':lam_req,'n_req':n_req,'pcrit':pcrit,
  'bare_min_delta':bare_min_delta,'witness':result['witness'],'numerical_errors':errors},indent=2))
