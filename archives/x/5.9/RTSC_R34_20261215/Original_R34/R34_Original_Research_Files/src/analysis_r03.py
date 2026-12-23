#!/usr/bin/env python3
"""R03: passive optical-scaffold Schur complement and electron-density screen.
This is an exact CHANNEL-SPACE model, not an atomistic material prediction.
The historical R01 and R02 source/figures are retained in the cumulative zip.
"""
from pathlib import Path
import csv, json, math
import numpy as np
from scipy import constants as co
from scipy.optimize import brentq
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'results'; FIG=ROOT/'figures'; SRC=ROOT/'src'
for directory in (RES, FIG): directory.mkdir(parents=True, exist_ok=True)
MU_STAR=.12; MU_C=.12; SIGMA=1.; DELTA=.1; OMEGA_B_MEV=260.
LATTICE_A=.4e-9; XY_COEFF=2.2017; MB=co.m_e; XI_OVER_R=.2
LAMBDA_R02=2.6; K_R02=1.3; K_R03=1.4; NS_R02=5.8e27
NS_R03=7.0e27; NE_R03=4.0e28; ETA_LIMIT=.1; HOST_Q_MASS=1.
D=1-0.62*MU_STAR; L1=2.46*(1+3.8*MU_STAR)
CMEV=1e-3*co.e/(1.2*co.k)


def pair(lam,omega_b=OMEGA_B_MEV):
    den=D*lam-MU_STAR
    if den<=0: return 0.
    f1=(1.+(lam/L1)**1.5)**(1/3)
    return float(omega_b*CMEV*f1/(1.+lam)**.5*math.exp(-1.04*(1+lam)/den))


def phase(lam,ns=NS_R03):
    return float(XY_COEFF*co.hbar**2*ns*LATTICE_A/(4*MB*co.k*(1+lam)))


def u_from_lambda(lam):
    return math.exp(SIGMA**2/2)*lam/(1+lam)


def pdom(lam, sigma=SIGMA, mu=MU_C):
    return math.exp(sigma*sigma/2)*(1-mu/((1+lam)*(lam+mu)))-1


def EF_eV(ne,m_band=MB):
    return co.hbar**2*(3*math.pi**2*ne)**(2/3)/(2*m_band*co.e)


def eta(lam, ne=NE_R03):
    return lam*(OMEGA_B_MEV/1000)/math.sqrt(1+lam)/EF_eV(ne)


def ne_threshold(lam, eta0=ETA_LIMIT):
    E_req_J=(lam*OMEGA_B_MEV/1000/math.sqrt(1+lam)/eta0)*co.e
    return float((2*MB*E_req_J/co.hbar**2)**1.5/(3*math.pi**2))


def model(lam,k,K,ns,ne):
    b=math.exp(-SIGMA**2/2);u=u_from_lambda(lam);a=1-u
    p=k*K/(k+K);d0=a+p;d1=1-u*b
    mat=np.array([[a+k,-k],[-k,k+K]],float)
    eig=np.linalg.eigvalsh(mat)
    if d0<=0: raise ValueError('unstable input')
    kappa0=u/d0-MU_C;kappa1=u*b/d1
    omega1=OMEGA_B_MEV*math.sqrt(d1)
    return dict(lambda_value=lam, sigma=SIGMA,k=k,K=K,normalization_omega_b_meV=OMEGA_B_MEV,
                u=u,a=a,p_eff=p,p_dom=pdom(lam),
                d0=d0,d1=d1,uniform_eigen_min=float(eig[0]),uniform_eigen_max=float(eig[1]),
                full_min_eigen=float(min(eig[0],d1,HOST_Q_MASS)),
                kappa_uniform=kappa0,kappa_first_even=kappa1,kappa_gap=kappa1-kappa0,
                pairing_K=pair(lam), phase_K=phase(lam,ns),
                joint_screen_K=min(pair(lam),phase(lam,ns)),
                optical_active_meV=omega1,
                ne_per_m3=ne,ns_per_m3=ns,ns_over_ne=ns/ne,
                EF_eV=EF_eV(ne),Migdal_indicator=eta(lam,ne),Migdal_assigned_limit=ETA_LIMIT,
                spring_N_per_m_each=(k*co.m_p*(OMEGA_B_MEV/1000*co.e/co.hbar)**2))

# Exact R02 reproduction from positive k,K rather than postulating p:
old=model(LAMBDA_R02,K_R02,K_R02,NS_R02,NS_R02)
assert abs(old['p_eff']-.65)<1e-14
assert abs(old['joint_screen_K']-302.59227620341557)<1e-8
assert abs(old['d0']-.4592568600499075)<1e-12
assert old['full_min_eigen']>.1 and old['kappa_gap']>0.

# New R03: independent pairing/phase balance with a larger, FIXED hypothetical ns.
lamopt=brentq(lambda lam:pair(lam)-phase(lam,NS_R03),2.0,5.0,xtol=5e-14,rtol=9e-15)
opt=model(lamopt,K_R03,K_R03,NS_R03,NE_R03)
lam_low=brentq(lambda lam:pair(lam)-300.,2.,3.,xtol=5e-14,rtol=9e-15)
lam_phase_max=XY_COEFF*co.hbar**2*NS_R03*LATTICE_A/(4*MB*co.k*300.)-1
lam_eta_max=brentq(lambda lam:eta(lam,NE_R03)-ETA_LIMIT,2.,5.,xtol=5e-14,rtol=9e-15)
lam_upper=min(lam_phase_max,lam_eta_max,9.)

assert opt['p_eff']>opt['p_dom']
assert opt['full_min_eigen']>.1
assert opt['joint_screen_K']>300
assert opt['Migdal_indicator']<ETA_LIMIT
assert opt['ns_over_ne']<1
assert lam_low <lamopt<lam_upper
# Check the claimed entire interval, including all constraint endpoints.
interval_grid=np.linspace(lam_low,lam_upper,1501)
interval_min_eig=1e10
interval_min_kernel_gap=1e10
interval_min_T_pair=1e10
interval_min_T_phase=1e10
interval_max_eta=-1.
for lam in interval_grid:
    t=model(float(lam),K_R03,K_R03,NS_R03,NE_R03)
    interval_min_eig=min(interval_min_eig,t['full_min_eigen'])
    interval_min_kernel_gap=min(interval_min_kernel_gap,t['kappa_gap'])
    interval_min_T_pair=min(interval_min_T_pair,t['pairing_K'])
    interval_min_T_phase=min(interval_min_T_phase,t['phase_K'])
    interval_max_eta=max(interval_max_eta,t['Migdal_indicator'])
assert interval_min_eig>.1 and interval_min_kernel_gap>0
assert interval_min_T_pair>=300-1e-8 and interval_min_T_phase>=300-1e-8
assert interval_max_eta<=ETA_LIMIT+1e-12
# In the physical q=0 interpretation, Fourier inversion forces a full-range kernel.
physical_zero_mode_inversion_error=0.
for nsites in (4,7,12):
    spectral=np.zeros((nsites,nsites,nsites),complex)
    spectral[0,0,0]=1.
    realspace=np.fft.ifftn(spectral)
    physical_zero_mode_inversion_error=max(physical_zero_mode_inversion_error,
                                          float(np.max(np.abs(realspace-1/nsites**3))))
assert physical_zero_mode_inversion_error<1e-14

# Proof-useful sensitivities, one knob at a time, with all other parameters fixed.
robust={
 'lambda_screen_min':lam_low,'lambda_screen_phase_max':lam_phase_max,
 'lambda_eta_max':lam_eta_max,'lambda_combined_max':lam_upper,
 'common_fractional_spring_drop_max':1-opt['p_dom']/opt['p_eff'],
 'bare_phonon_energy_fractional_drop_max':1-300/opt['pairing_K'],
 'ns_fractional_drop_max':1-300/opt['phase_K'],
 'ne_fractional_drop_max':1-ne_threshold(lamopt)/NE_R03,
 'n_e_required_1e28_per_m3':ne_threshold(lamopt)/1e28,
 'dimensionless_total_spring_budget_min':4*opt['p_dom'],
 'flat_band_superfluid_carriers_per_a3_cell':NS_R03*LATTICE_A**3,
 'normal_carriers_per_a3_cell':NE_R03*LATTICE_A**3,
 'active_optical_frequency_rad_s':opt['optical_active_meV']/1000*co.e/co.hbar,
 'mol_supercell_host_1proton_normalized_spring_N_m':K_R03*co.m_p*(OMEGA_B_MEV/1000*co.e/co.hbar)**2,
}
assert robust['common_fractional_spring_drop_max']>0

# Assert elementary Schur/dynamical criteria over random subcritical matrices:
rng=np.random.default_rng(10112026)
max_schur_error=0.
max_matrix_inverse_error=0.
full_margin_equiv_fail=0
for _ in range(15000):
    x=float(rng.uniform(.05,1.7)); kk=float(rng.uniform(.07,3.2)); KK=float(rng.uniform(.08,4.))
    m=float(rng.uniform(.12,4.0)); b=math.exp(-SIGMA**2/2)
    A=np.array([[1-x+kk,-kk],[-kk,kk+KK]])
    Schur=(1-x)+kk*KK/(kk+KK)
    determinant=np.linalg.det(A)
    max_schur_error=max(max_schur_error,abs(determinant/(kk+KK)-Schur))
    if abs(Schur)>1e-4:
        # Algebraic inverse check, even when D is indefinite.
        entry=(np.linalg.inv(A))[0,0]
        max_matrix_inverse_error=max(max_matrix_inverse_error,abs(entry-1/Schur))
    eigmin=min(float(np.linalg.eigvalsh(A)[0]),1-x*b,m)
    exact_criterion= (m>=DELTA and 1-x*b>=DELTA and kk+KK>DELTA and
       (1-x+kk-DELTA)-kk*kk/(kk+KK-DELTA)>=0)
    # Ignore a possible <1e-12 boundary floating-point tie in Monte Carlo draws.
    if (eigmin>=DELTA)!=exact_criterion: full_margin_equiv_fail+=1
assert max_schur_error<1e-13
assert max_matrix_inverse_error<1e-7
assert full_margin_equiv_fail==0

# Fully diagonalized 2-field Fourier operator: physical host coupling only at index n=0.
N=16;grid=2*math.pi*np.arange(N)/N
k0,k1,k2=np.meshgrid(grid,grid,grid,indexing='ij')
idx=np.fft.fftfreq(N)*N
n0,n1,n2=np.meshgrid(idx,idx,idx,indexing='ij')
fourier_g=np.exp(-SIGMA**2*(n0*n0+n1*n1+n2*n2)/2)
uniform=(n0==0)&(n1==0)&(n2==0)
a_spec=1-opt['u']*fourier_g+K_R03*uniform
b_spec=(K_R03+K_R03)*uniform+HOST_Q_MASS*(~uniform)
c_spec=-K_R03*uniform
schur_spec=a_spec-c_spec**2/b_spec
Dtarget_spec=1-opt['u']*fourier_g+opt['p_eff']*uniform
max_fft_symbol_error=float(np.max(np.abs(schur_spec-Dtarget_spec)))
assert max_fft_symbol_error<1e-12
F0=np.ones((N,N,N))
F1=np.cos(k0)
def apply(f,spec): return np.fft.ifftn(np.fft.fftn(f)*spec).real
ftest={
 'D_eff_constant':float(np.linalg.norm(apply(F0,schur_spec)-opt['d0']*F0)/np.linalg.norm(F0)),
 'D_eff_even_harmonic':float(np.linalg.norm(apply(F1,schur_spec)-opt['d1']*F1)/np.linalg.norm(F1)),
 'D_eff_exact_schur_pointwise':max_fft_symbol_error,
}
assert max(ftest.values())<1e-12

# High precision independent check of the optimized intersection.
mp.mp.dps=65
mu=mp.mpf('0.12'); dm=mp.mpf('1')-mp.mpf('.62')*mu
L1mp=mp.mpf('2.46')*(1+mp.mpf('3.8')*mu)
co_hbar=mp.mpf(str(co.hbar));co_k=mp.mpf(str(co.k));co_m=mp.mpf(str(co.m_e));co_e=mp.mpf(str(co.e))

def pair_mp(l):
    f1=(1+(l/L1mp)**mp.mpf('1.5'))**(mp.mpf(1)/3)
    return mp.mpf('260')*mp.mpf('0.001')*co_e/(mp.mpf('1.2')*co_k)*f1/mp.sqrt(1+l)*mp.exp(-mp.mpf('1.04')*(1+l)/(dm*l-mu))

def phase_mp(l):
    return mp.mpf('2.2017')*co_hbar**2*mp.mpf('7.0e27')*mp.mpf('0.4e-9')/(4*co_m*co_k*(1+l))
lambda_mp=mp.findroot(lambda l:pair_mp(l)-phase_mp(l),(mp.mpf('3.1'),mp.mpf('3.3')))
mp_abs_lambda_error=float(abs(lambda_mp-mp.mpf(str(lamopt))))
assert mp_abs_lambda_error<3e-13

result={
 'meaning':'R03 exact two-field passive harmonic scaffold + hypothetical screening; NOT an identified ambient-pressure superconductor',
 'historical_R02_reproduced_by_springs':old,
 'optimized_R03_hypothetical_witness':opt,
 'one_at_a_time_robustness':robust,
 'checks':{'property_test_count':15000,'schur_det_max_error':max_schur_error,
           'matrix_inverse_max_error':max_matrix_inverse_error,
           'operator_symbol_max_error':max_fft_symbol_error,
           'full_margin_criterion_mismatches':full_margin_equiv_fail,
           'verified_coupling_interval_grid_points':1501,
           'coupling_interval_min_full_eig':interval_min_eig,
           'coupling_interval_min_kappa_gap':interval_min_kernel_gap,
           'coupling_interval_min_pair_K':interval_min_T_pair,
           'coupling_interval_min_phase_K':interval_min_T_phase,
           'coupling_interval_max_eta':interval_max_eta,
           'physical_qzero_inverse_fourier_max_error':physical_zero_mode_inversion_error,
           'independent_mpmath_abs_lambda_error':mp_abs_lambda_error,
           **ftest},
 'model_assumptions':['The host oscillator is coupled selectively through P0 in momentum-form-factor Hilbert space',
    'Atomic force constants, acoustic branches, anharmonicity and free energies are not computed',
    'Allen-Dynes f1 with f2=1 and XY screen are phenomenological, not exact Tc',
    'Fermi energy assumes parabolic 3D single-band bare mass m_e and density n_e',
    'eta <= 0.1 is an assigned conservative heuristic screen, not an exact Migdal theorem',
    'Möbius sector switching presupposes an engineered physical exchange junction']}
with (RES/'r03_computed_results.json').open('w') as f: json.dump(result,f,indent=2)

# Numeric table demonstrating relation among spectra, phases, electron density.
with (RES/'r03_joint_lambda_scan.csv').open('w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['lambda','T_pair_K','T_phase_K','T_screen_K','D_min_full','kappa_gap','Migdal_indicator','p_dom','joint_pass_300_and_eta'])
    for lam in np.linspace(2.25,4.0,351):
        t=model(float(lam),K_R03,K_R03,NS_R03,NE_R03)
        ok=t['joint_screen_K']>=300 and t['full_min_eigen']>=DELTA and t['kappa_gap']>=0 and t['Migdal_indicator']<=ETA_LIMIT
        writer.writerow([lam,t['pairing_K'],t['phase_K'],t['joint_screen_K'],t['full_min_eigen'],t['kappa_gap'],t['Migdal_indicator'],t['p_dom'],int(ok)])

with (RES/'r03_host_spring_scan.csv').open('w',newline='') as f:
    writer=csv.writer(f)
    writer.writerow(['matched_k_K','p_eff','uniform_eigen_min','full_min_eigen','kappa_gap','selects_first_even'])
    for spring in np.linspace(.7,1.65,191):
        t=model(lamopt,float(spring),float(spring),NS_R03,NE_R03)
        writer.writerow([spring,t['p_eff'],t['uniform_eigen_min'],t['full_min_eigen'],t['kappa_gap'],int(t['kappa_gap']>=0)])

# TeX quantities centralized.
items={
 'RthreeLambda':'%.9f'%lamopt,
 'RthreePair':'%.6f'%opt['pairing_K'],
 'RthreePhase':'%.6f'%opt['phase_K'],
 'RthreeScreen':'%.6f'%opt['joint_screen_K'],
 'RthreePdom':'%.9f'%opt['p_dom'],
 'RthreePEff':'%.6f'%opt['p_eff'],
 'RthreeDZero':'%.9f'%opt['d0'],
 'RthreeDOne':'%.9f'%opt['d1'],
 'RthreeMinEigen':'%.9f'%opt['full_min_eigen'],
 'RthreeUniformMin':'%.9f'%opt['uniform_eigen_min'],
 'RthreeUniformMax':'%.9f'%opt['uniform_eigen_max'],
 'RthreeKGap':'%.9f'%opt['kappa_gap'],
 'RthreeOmegaOne':'%.6f'%opt['optical_active_meV'],
 'RthreeFermi':'%.6f'%opt['EF_eV'],
 'RthreeEta':'%.8f'%opt['Migdal_indicator'],
 'RthreeNeThreshold':'%.6f'%(ne_threshold(lamopt)/1e28),
 'RthreeSpringNewton':'%.6f'%opt['spring_N_per_m_each'],
 'RthreeRelativeSpringDrop':'%.6f'%(100*robust['common_fractional_spring_drop_max']),
 'RthreeOmegaDrop':'%.6f'%(100*robust['bare_phonon_energy_fractional_drop_max']),
 'RthreeNeDrop':'%.6f'%(100*robust['ne_fractional_drop_max']),
 'RthreeLambdaMin':'%.9f'%lam_low,
 'RthreeLambdaMax':'%.9f'%lam_upper,
 'RthreeLambdaPhaseMax':'%.9f'%lam_phase_max,
 'RthreeLamEtaMax':'%.9f'%lam_eta_max,
 'RthreeSchurMax':'%.3e'%max_schur_error,
 'RthreeInvMax':'%.3e'%max_matrix_inverse_error,
 'RthreeFFTMax':'%.3e'%max(ftest.values()),
 'RthreeMpmathDelta':'%.3e'%mp_abs_lambda_error,
 'RthreeUniformOldMin':'%.6f'%old['uniform_eigen_min'],
 'RthreeInitialEta':'%.6f'%old['Migdal_indicator'],
 'RthreeSpringBudget':'%.6f'%robust['dimensionless_total_spring_budget_min'],
 'RthreeCarriersPerCell':'%.6f'%robust['normal_carriers_per_a3_cell'],
 'RthreeSuperfluidPerCell':'%.6f'%robust['flat_band_superfluid_carriers_per_a3_cell'],
}
with (SRC/'r03_numbers.tex').open('w') as f:
    for key,val in items.items(): f.write('\\newcommand{\\'+key+'}{'+val+'}\n')

# Journal figures: quantitative, reproducible and editable via source.
plt.rcParams.update({'font.size':10,'figure.dpi':125})
ls=np.linspace(2.2,4.0,600)
pvals=np.array([pair(float(l)) for l in ls]);fvals=np.array([phase(float(l)) for l in ls]);
fig,ax=plt.subplots(figsize=(7.6,4.2))
ax.plot(ls,pvals,label='Linked optical-phonon pairing screen',linewidth=2.2)
ax.plot(ls,fvals,label='3D XY stiffness screen',linewidth=2.2)
ax.plot(ls,np.minimum(pvals,fvals),label='Joint screen = min(two scales)',linewidth=2.4,linestyle='--')
ax.axhline(300.,ls=':',linewidth=1.,color='black')
ax.axvline(lamopt,ls=':',linewidth=1.0,color='grey')
ax.scatter([lamopt],[opt['joint_screen_K']],s=50,zorder=4,color='black')
ax.annotate('%.3f K, $\\lambda=%.4f$'%(opt['joint_screen_K'],lamopt),(lamopt,opt['joint_screen_K']),xytext=(2.38,345),arrowprops={'arrowstyle':'->'})
ax.axvspan(lam_low,lam_upper,alpha=.08,label='300 K + assigned $\\eta\\leq 0.10$')
ax.set(xlabel='Optical softening / pairing strength $\\lambda$',ylabel='Screening temperature (K)',ylim=(275,370))
ax.grid(alpha=.18);ax.legend(fontsize=8,loc='upper right');fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'r03_joint_optimum.{ext}',dpi=190)
plt.close(fig)

springs=np.linspace(.65,1.8,250)
p_s=springs/2
umins=[];stiffmins=[];gaps=[]
for spring in springs:
    trial=model(lamopt,float(spring),float(spring),NS_R03,NE_R03)
    umins.append(trial['uniform_eigen_min']);stiffmins.append(trial['full_min_eigen']);gaps.append(trial['kappa_gap'])
fig,ax=plt.subplots(figsize=(7.6,4.2))
ax.plot(springs,umins,label='Smaller eigenvalue of full two-field uniform block')
ax.plot(springs,stiffmins,'--',label='Global optical-sector lower eigenvalue')
ax.plot(springs,gaps,':',lw=2,label='Even-channel advantage ($\\kappa_1-\\kappa_0$)')
ax.axhline(.1,color='gray',lw=1,ls='-.',label='Required positivity margin')
ax.axhline(0,color='black',lw=.8)
ax.axvline(K_R03,color='black',lw=1,ls=':')
ax.scatter([K_R03],[opt['full_min_eigen']],color='black',s=45,zorder=4)
ax.set(xlabel='Matched spring strength: $k=K$',ylabel='Dimensionless value',ylim=(-.4,.8))
ax.grid(alpha=.2);ax.legend(fontsize=8,loc='lower right');fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'r03_host_scaffold_spectrum.{ext}',dpi=190)
plt.close(fig)

narr=np.linspace(0.5e28,5e28,350);etaarr=np.array([eta(lamopt,float(x)) for x in narr])
fig,ax=plt.subplots(figsize=(7.6,4.2))
ax.plot(narr/1e28,etaarr,label='$\\eta=\\lambda\\hbar\\omega_1/E_F$ (parabolic-band estimate)',lw=2.4)
ax.axhline(.1,color='black',ls=':',lw=1.2,label='User-assigned screening cutoff 0.10')
ax.axvline(ne_threshold(lamopt)/1e28,color='gray',ls=':',label='Required $n_e$ at $\\eta=0.10$')
ax.plot([NE_R03/1e28],[opt['Migdal_indicator']],'o',color='black',label='New R03 witness')
ax.set(xlabel='Hypothetical normal-state electron density ($10^{28}$ m$^{-3}$)',ylabel='Dimensionless indicator',ylim=(0,.38))
ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
for ext in ('pdf','png'):fig.savefig(FIG/f'r03_fermi_adiabaticity.{ext}',dpi=190)
plt.close(fig)

# Model is exact, not a material: reproducible textual validation.
validation=f'''R03 exact channel-space model tests (generated by src/analysis_r03.py)\n\n'''+json.dumps(result,indent=2)+'\n'
(RES/'r03_validation.txt').write_text(validation)
print(json.dumps({'old_screen_K':old['joint_screen_K'],'R03_screen_K':opt['joint_screen_K'],
 'lambda_opt':lamopt,'full_min_eigen':opt['full_min_eigen'],
 'spring_p':opt['p_eff'],'pdom':opt['p_dom'],'eta':opt['Migdal_indicator'],
 'ne_threshold':ne_threshold(lamopt),'property_tests':15000,
 'max_matrix_inverse_error':max_matrix_inverse_error},indent=2))
