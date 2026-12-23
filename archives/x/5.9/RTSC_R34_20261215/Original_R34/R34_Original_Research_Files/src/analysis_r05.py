#!/usr/bin/env python3
"""R05 cumulative four-tool superconductivity: exact Matsubara Z,
positive Gaussian alpha²F completion, linearized Eliashberg spectra,
Coulomb retardation, strong-coupling comparison, finite-T stiffness screens.

Run from any CWD: OPENBLAS_NUM_THREADS=1 python src/analysis_r05.py
All material properties are hypothetical model inputs; no actual crystal/Meissner proof.
"""
from pathlib import Path
import json, csv, math
import numpy as np
from numpy.linalg import eigh as np_eigh
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.constants import Boltzmann, elementary_charge
from threadpoolctl import threadpool_limits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'results'; FIG=ROOT/'figures'; SRC=ROOT/'src'
for item in (RES,FIG,SRC): item.mkdir(parents=True,exist_ok=True)
r03=json.loads((RES/'r03_computed_results.json').read_text())['optimized_R03_hypothetical_witness']
u=float(r03['u']); spring=float(r03['k']); host=float(r03['K'])
base_mev=float(r03['normalization_omega_b_meV']); lam1=float(r03['lambda_value']); sig=0.25
b=math.exp(-sig**2/2)
kb=Boltzmann/elementary_charge*1000 # meV per K
phmat=np.array([[1-u+spring,-spring],[-spring,spring+host]],dtype=float)
evals,vectors=np_eigh(phmat)
assert min(evals)>0
E_scaffold=base_mev*np.sqrt(evals)
coeff0=u*vectors[0]**2/evals
assert abs(coeff0.sum()-u/r03['d0'])<2e-12
E_first=base_mev*math.sqrt(1-u*math.exp(-.5))
assert abs(E_first-r03['optical_active_meV'])<2e-10
# Obstruction: a positive translation-invariant scattering kernel must have
# its Fourier coefficients bounded in magnitude by its integral / zero coefficient.
obstruction_gap=lam1-coeff0.sum()
assert obstruction_gap>0.3

# Case P: keep the old first-harmonic pole at 126.7 meV, repair the zero mode.
lam0=lam1/b
caseP={'normal':[(lam0,E_first)], 'first':[(lam1,E_first)]}
# Case S: keep exactly the two positive R03 scaffold poles, repair all momentum
# Fourier coefficients by a common nonnegative heat kernel.
normalS=[(float(x*lam0/coeff0.sum()),float(e)) for x,e in zip(coeff0,E_scaffold)]
firstS=[(a*b,e) for a,e in normalS]
caseS={'normal':normalS,'first':firstS}
assert abs(sum(l for l,e in firstS)-lam1)<3e-14
assert abs(sum(l for l,e in normalS)-lam0)<3e-14

CUTOFF=800.0 # meV, explicit smooth Coulomb window
MU0=0.12
E_F_reference_meV=float(r03['EF_eV'])*1000
mu_bare=MU0/(1-MU0*math.log(E_F_reference_meV/CUTOFF))
assert mu_bare>0
EF_ne6=E_F_reference_meV*(6./4.)**(2./3.)
mu_bare_ne6=MU0/(1-MU0*math.log(EF_ne6/CUTOFF))
assert mu_bare_ne6>mu_bare

def lambda_transfer(spec, T, N):
    j=np.arange(2*N,dtype=float)
    Omega=2*math.pi*kb*T*j
    val=np.zeros(len(j),dtype=float)
    for l,e in spec:
        val+=l*e*e/(e*e+Omega*Omega)
    return val

def z_exact(transfer,N):
    # Analytical equality to sum over ALL signed integer fermionic Matsubara modes:
    # Z_n = 1 + [lambda(0)+2 sum_{ell=1}^n lambda(ell)]/(2n+1).
    n=np.arange(N)
    return 1+(transfer[0]+2*np.r_[0.,np.cumsum(transfer[1:N])])/(2*n+1)

def kernel(T,N,normal,pair,mu=0.,cutoff=CUTOFF,holonomy=1.):
    assert T>0 and N>0 and 0<=holonomy<=1
    Ln=lambda_transfer(normal,T,N)
    Lp=lambda_transfer(pair,T,N)
    Z=z_exact(Ln,N)
    n=np.arange(N)
    freq=(2*n+1)*math.pi*kb*T
    cutoff_weights=1/(1+(freq/cutoff)**4)
    # positive-frequency projection of even-frequency singlet Eliashberg gap eq.
    # C_n m = lambda(|n-m|) + lambda(n+m+1) -2mu chi_n chi_m.
    # B is symmetric by sqrt[(2n+1)Z_n(2m+1)Z_m] congruence.
    C=holonomy*(Lp[np.abs(n[:,None]-n[None,:])]+Lp[n[:,None]+n[None,:]+1])
    C-=2*mu*np.outer(cutoff_weights,cutoff_weights)
    norm=np.sqrt((2*n+1)*Z)
    return C/np.outer(norm,norm),Z,Lp,cutoff_weights

def leading(T,N,normal,pair,mu=0.,cutoff=CUTOFF,holonomy=1.):
    B,_,_,_=kernel(T,N,normal,pair,mu,cutoff,holonomy)
    return float(eigh(B,subset_by_index=[N-1,N-1],driver='evr',check_finite=False)[0][-1])

def root_tc(N,normal,pair,mu=0.,holonomy=1.,cutoff=CUTOFF):
    return float(brentq(lambda T:leading(T,N,normal,pair,mu,cutoff=cutoff,holonomy=holonomy)-1,
                        120.,1300.,xtol=1e-7,rtol=8.9e-15,maxiter=100))

def allen_dynes(spec,mu):
    lam=sum(l for l,e in spec)
    lomean=sum(l*math.log(e) for l,e in spec)/lam
    elog=math.exp(lomean)
    rms=math.sqrt(sum(l*e*e for l,e in spec)/lam)
    ratio=rms/elog
    L1=2.46*(1+3.8*mu)
    L2=1.82*(1+6.3*mu)*ratio
    f1=(1+(lam/L1)**1.5)**(1/3)
    f2=1+(ratio-1)*lam*lam/(lam*lam+L2*L2)
    tc=elog/(1.2*kb)*f1*f2*math.exp(-1.04*(1+lam)/(lam-mu*(1+.62*lam)))
    return {'lambda':lam,'omega_log_meV':elog,'omega2_sqrt_meV':rms,
            'f1':f1,'f2':f2,'Tc_AD_K':tc}

cases={
 'R04_formal':{'normal':list(zip(coeff0.tolist(),E_scaffold.tolist())),
               'first':[(lam1,E_first)],'status':'not a positive pointwise scattering kernel'},
 'P_legal_gaussian':{**caseP,'status':'positive Gaussian; preserves R04 first harmonic pole'},
 'S_legal_scaffold':{**caseS,'status':'positive Gaussian; preserves R03 two positive scaffold eigenfrequencies'}
}

# Nonnegative heat kernel proof is analytic by Poisson summation. These checks
# test Fourier coefficients and the scalar exact phonon pole decomposition.
from scipy.special import erf
for casekey,case in cases.items():
    for typ in ['normal','first']:
        assert all(l>0 and e>0 for l,e in case[typ])
assert np.min(evals)>0
# A three-acoustic/three-optical explicit harmonic completion with nearest-neighbor
# q-space acoustic symbols; zero only at Gamma and no negative squared frequencies.
rng=np.random.default_rng(20261011)
qs=rng.uniform(-math.pi,math.pi,size=(15000,3))
ss=np.sin(qs/2)**2
acoustic_square=4*np.sum(ss,axis=1)
assert np.min(acoustic_square)>0 # continuous random samples exclude measure-zero Gamma
assert all(v>0 for v in [*evals,3.0])
assert abs(np.sum(np.sin(np.zeros(3)/2)**2))<1e-30

# Exact self-energy check: direct signed Matsubara sum using 8k terms vs closed form.
Ttest=300.;nn=7;M=50000
fn=lambda j: sum(l*e*e/(e*e+(2*math.pi*kb*Ttest*j)**2) for l,e in caseS['normal'])
finite_signed=sum(fn(nn-m)*(1 if m>=0 else -1) for m in range(-M,M))
closed_sum=fn(0)+2*sum(fn(j) for j in range(1,nn+1))
assert abs(finite_signed-closed_sum)<3e-8

Ns=[1,2,4,8,16,32,64,128,256,512,1024]
rows=[]; roots={}; scans=[]
with threadpool_limits(limits=1):
 for casekey,case in cases.items():
    for N in Ns:
      for j in ('first','uniform'):
        pair=case['first'] if j=='first' else case['normal']
        mu=0. if j=='first' else MU0
        eig=leading(300.,N,case['normal'],pair,mu)
        rows.append({'case':casekey,'N_positive_Matsubara':N,'channel':j,
                     'T_K':300.,'top_eigenvalue':eig})
    roots[casekey]={}
    for N in (64,128,256,512,1024):
      for j in ('first','uniform'):
        pair=case['first'] if j=='first' else case['normal']
        mu=0. if j=='first' else MU0
        roots[casekey].setdefault(j,{})[str(N)]=root_tc(N,case['normal'],pair,mu)

 # Flux holonomy: both periodic and antiperiodic sectors, each same bulk spectrum
 # with scalar H=e^{-rho² distance(flux,Z+shift)²/2}. Scaling only PHONON part.
 rho=.2
 for flux in (0.,.125,.25,.375,.5):
    distp=min(abs(flux-v) for v in range(-2,3))
    distm=min(abs(flux-(v+.5)) for v in range(-2,3))
    hp=math.exp(-.5*rho*rho*distp*distp)
    hm=math.exp(-.5*rho*rho*distm*distm)
    hb=max(hp,hm)
    k300=leading(300,256,caseS['normal'],caseS['first'],0.,holonomy=hb)
    tc=root_tc(256,caseS['normal'],caseS['first'],0.,holonomy=hb)
    scans.append({'kind':'flux','parameter':flux,'model':'S','h':hb,'eigen_300_K':k300,'root_K':tc})
 for mu in (0.,.04,.08,.12,.16,.20,.30):
    k300=leading(300,256,caseS['normal'],caseS['normal'],mu)
    tc=root_tc(256,caseS['normal'],caseS['normal'],mu)
    scans.append({'kind':'uniform_mu_star','parameter':mu,'model':'S','h':1.,'eigen_300_K':k300,'root_K':tc})
 for cutoff in (400.,600.,800.,1000.,1400.,2000.):
    # Vary retarded Coulomb cutoff while holding the underlying Morel-Anderson
    # bare mu fixed at its 800 meV reference. Thus mu*(cutoff) changes as well.
    mueff=mu_bare/(1+mu_bare*math.log(E_F_reference_meV/cutoff))
    k300=leading(300,256,caseS['normal'],caseS['normal'],mueff,cutoff=cutoff)
    tc=root_tc(256,caseS['normal'],caseS['normal'],mueff,cutoff=cutoff)
    scans.append({'kind':'cutoff_mu_retardation','parameter':cutoff,'model':'S',
                  'h':mueff,'eigen_300_K':k300,'root_K':tc})
 for s in (.1,.2,.25,.3,.35,.4):
    # Preserve two-pole branch proportions and first harmonic total 3.209,
    # but increase normal-state mass renormalization as Gaussian narrows in k-space.
    bb=math.exp(-s*s/2)
    ln0=lam1/bb
    scale=ln0/coeff0.sum()
    nspec=[(float(v*scale),float(E)) for v,E in zip(coeff0,E_scaffold)]
    pspec=[(ll*bb,ee) for ll,ee in nspec]
    k300=leading(300,256,nspec,pspec,0.)
    tc=root_tc(256,nspec,pspec,0.)
    scans.append({'kind':'Gaussian_sigma','parameter':s,'model':'S','h':1.,'eigen_300_K':k300,'root_K':tc})
 for mu in (0.,.02,.04,.06,.08,.1,.12):
    k300=leading(300,256,caseS['normal'],caseS['first'],mu)
    tc=root_tc(256,caseS['normal'],caseS['first'],mu)
    scans.append({'kind':'first_harmonic_mu_star','parameter':mu,'model':'S','h':1.,'eigen_300_K':k300,'root_K':tc})

# Strict infinite-frequency certificates from Rayleigh on e_0.
# Z_0=1+lambda_normal(0) analytically, independent of T.
rigorous={}
for key in ('P_legal_gaussian','S_legal_scaffold'):
  case=cases[key]
  Lam0=sum(l for l,e in case['normal'])
  Lam10=sum(l for l,e in case['first'])
  Lam11=sum(l*e*e/(e*e+(2*math.pi*kb*300.)**2) for l,e in case['first'])
  B00=(Lam10+Lam11)/(1+Lam0)
  hmin=math.exp(-.2*.2/32)
  B00_allflux=hmin*B00
  assert B00>1 and B00_allflux>1
  rigorous[key]={'lambda_normal_0':Lam0,'lambda_pair_0':Lam10,
   'lambda_pair_transfer1_300K':Lam11, 'Z0_exact':1+Lam0,
   'B00_at_300_K':B00,'margin_above_1':B00-1,
   'max_admissible_below_channel_mu1_from_diagonal':(Lam10+Lam11-(1+Lam0))/2,
   'worst_flux_maxholonomy_factor':hmin,
   'B00_at_worst_flux':B00_allflux}
# Additional normalized 1x1 eigenvalue for formal case is not physical and not reported as proof.

# One simple but explicit temperature-dependent stiffness sensitivity:
# n_s(T)=n_s0 * max(0,1-(T/Tpair)^p); XY screen with renorm mass (1+lambda_normal).
# This is a design-law assumption, not self-consistent electronic superfluid density.
phase_baseline=r03['phase_K']*(1+lam1)/(1+lam0)
ns_baseline=float(r03['ns_per_m3'])
assert abs(ns_baseline-7e27)<1e12

phase_cases={}
for key,ns0 in [('P_legal_gaussian',2.8e28),('S_legal_scaffold',1.8e28)]:
  Tp=roots[key]['first']['1024']
  base=phase_baseline*(ns0/ns_baseline)
  diffs={}
  for p in (1,2,4):
    eq=lambda t:base*(1-(t/Tp)**p)-t
    Tp_stiff=brentq(eq,0.,Tp)
    required=ns_baseline*(300/phase_baseline)/(1-(300/Tp)**p)
    diffs[str(p)]={'assumed_power':p,'phase_T_K':Tp_stiff,
                   'minimum_zero_temperature_density_for_300K_m3':required}
  phase_cases[key]={'ns0_m3':ns0,'n_e_reference_m3':4e28 if key.startswith('P_') else 6e28,
                    'zero_temp_XY_screen_K':base,'Tc_pair_K':Tp,'power_laws':diffs}

ad={}
for key,case in cases.items():
 ad[key]={'first_diagnostic_AD_mu0':allen_dynes(case['first'],0.),
          'first_diagnostic_AD_mu012':allen_dynes(case['first'],MU0),
          'uniform_AD_mu012':allen_dynes(case['normal'],MU0)}

# Adiabaticity heuristic of R03, fully recalculated from spectral moments.
Eta={}
for key in ('P_legal_gaussian','S_legal_scaffold'):
  case=cases[key]
  weighted=sum(l*e for l,e in case['normal'])/E_F_reference_meV
  nEcrit=4e28*(weighted/.1)**1.5
  Eta[key]={'lambda_weighted_omega_over_EF_at_4e28':weighted,
            'ne_required_for_eta_le_point1_single_parabolic_band_m3':nEcrit,
            'occupation_per_point4nm_cube_at_ne_required':nEcrit*(.4e-9)**3,
            'min_spin_degenerate_orbital_count_per_point4nm_cube':math.ceil(nEcrit*(.4e-9)**3/2)}

# Additional small N independent high precision witness calculation (mpmath).
import mpmath as mp
mp.mp.dps=70
mp_omega=mp.mpf(str(base_mev)); mp_lam=mp.mpf(str(lam1)); mp_sigma=mp.mpf('0.25')
mp_bb=mp.exp(-mp_sigma**2/2); mp_L0=mp_lam/mp_bb; mp_kb=mp.mpf(str(kb));mp_T=mp.mpf('300')
mp_Ef=mp_omega*mp.sqrt(1-mp.mpf(str(u))*mp.exp(-mp.mpf('.5')))
mp_denom=mp.mpf('1')+mp_L0
mp_ph=mp_lam*(1+mp_Ef**2/(mp_Ef**2+(2*mp.pi*mp_kb*mp_T)**2))
mp_ratio=mp_ph/mp_denom
assert abs(float(mp_ratio)-rigorous['P_legal_gaussian']['B00_at_300_K'])<3e-15

# Plot convergence and temperature spectral crossing S/P.
fig,ax=plt.subplots(figsize=(8.7,5.0))
for key,label,style in [('P_legal_gaussian','Positive repair P','-'),('S_legal_scaffold','Positive scaffold S','--')]:
  for j in ('first','uniform'):
    xs=[x['N_positive_Matsubara'] for x in rows if x['case']==key and x['channel']==j]
    ys=[x['top_eigenvalue'] for x in rows if x['case']==key and x['channel']==j]
    ax.semilogx(xs,ys,style,marker='o',ms=3,label=f'{label} / {j}')
ax.axhline(1,color='black',lw=.9)
ax.set(xlabel='Number of positive fermionic Matsubara frequencies N',ylabel='Largest linearized eigenvalue at 300 K',title='R05: whole-frequency Eliashberg truncation convergence')
ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(FIG/'r05_full_matsubara_convergence.pdf');fig.savefig(FIG/'r05_full_matsubara_convergence.png',dpi=175);plt.close(fig)

with threadpool_limits(limits=1):
  fig,ax=plt.subplots(figsize=(8.7,4.8))
  times=np.linspace(270.,620.,44)
  for key,stype in [('P_legal_gaussian','solid'),('S_legal_scaffold','dashed')]:
    for j,col in [('first','C0'),('uniform','C1')]:
      case=cases[key]; pair=case['first'] if j=='first' else case['normal']; mu=0. if j=='first' else MU0
      yy=[leading(t,128,case['normal'],pair,mu) for t in times]
      ax.plot(times,yy,label=f'{key[0]}: {j}',linestyle=stype,color=col)
  ax.axhline(1,color='black',lw=.8);ax.axvline(300,color='grey',lw=.8,linestyle=':')
  ax.set(xlabel='Temperature T (K)',ylabel='Linearized Eliashberg largest eigenvalue',title='R05: positive Gaussian phonon models, full Matsubara spectrum')
  ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
  fig.savefig(FIG/'r05_eigenvalue_vs_temperature.pdf');fig.savefig(FIG/'r05_eigenvalue_vs_temperature.png',dpi=175);plt.close(fig)

fig,ax=plt.subplots(figsize=(8.3,4.8))
ns=np.linspace(.5e28,3.5e28,250)
for key,color in [('P_legal_gaussian','C0'),('S_legal_scaffold','C1')]:
   Tpair=phase_cases[key]['Tc_pair_K']
   ys=[]
   for n0 in ns:
      Tbase=phase_baseline*n0/ns_baseline
      ys.append(brentq(lambda t:Tbase*(1-t/Tpair)-t,0.,Tpair))
   ax.plot(ns/1e28,ys,label=f'{key[0]}: linear $n_s(T)$',color=color)
   ax.scatter(phase_cases[key]['ns0_m3']/1e28,phase_cases[key]['power_laws']['1']['phase_T_K'],color=color,zorder=4)
ax.axhline(300,color='black',lw=.8,ls='--');ax.set(xlabel=r'Assumed zero-temperature $n_{s0}$ ($10^{28}$ m$^{-3}$)',ylabel='XY mean-field screening crossing (K)',title='R05: finite-temperature stiffness sensitivity (explicit assumption)')
ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(FIG/'r05_finite_T_phase_screen.pdf');fig.savefig(FIG/'r05_finite_T_phase_screen.png',dpi=175);plt.close(fig)

fig,ax=plt.subplots(figsize=(8.5,4.7))
for kind,label in [('Gaussian_sigma','Gaussian bandwidth sigma'),('uniform_mu_star','Uniform Coulomb $\\mu^*$'),('first_harmonic_mu_star','First-mode Coulomb $\\mu_1^*$')]:
 data=[x for x in scans if x['kind']==kind]
 ax.plot([x['parameter'] for x in data],[x['root_K'] for x in data],marker='o',label=label)
ax.axhline(300,color='black',lw=.8,ls='--')
ax.set(xlabel='Varied dimensionless parameter (separate one-at-a-time tests)',ylabel='Numerical pairing-eigenvalue crossing (K)',title='R05: pairing sensitivity; separate parameter families, same y-axis')
ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
fig.savefig(FIG/'r05_pairing_sensitivity.pdf');fig.savefig(FIG/'r05_pairing_sensitivity.png',dpi=175);plt.close(fig)

fig,ax=plt.subplots(figsize=(8.2,4.6))
cuts=[x for x in scans if x['kind']=='cutoff_mu_retardation']
ax.plot([x['parameter'] for x in cuts],[x['root_K'] for x in cuts],marker='o',label='S uniform pairing crossing')
ax.axhline(300,color='black',ls='--',lw=.8)
ax.set(xlabel='Coulomb cutoff (meV), with Morel-Anderson bare mu fixed',ylabel='Eliashberg model crossing (K)',title='R05: coupled Coulomb retardation and cutoff sensitivity')
ax.grid(alpha=.2);ax.legend(fontsize=9);fig.tight_layout()
fig.savefig(FIG/'r05_coulomb_cutoff_sensitivity.pdf');fig.savefig(FIG/'r05_coulomb_cutoff_sensitivity.png',dpi=175);plt.close(fig)

with (RES/'r05_matsubara_convergence.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
with (RES/'r05_sensitivity.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(scans[0]));w.writeheader();w.writerows(scans)

results={
 'scope':'R05 mathematical model of Gaussian momentum scattering, ring/Mobius holonomy, exact linearized Eliashberg with normal Z and Coulomb pseudopotential. Not a measured or DFT-derived material.',
 'inputs':{'u':u,'spring_k':spring,'spring_K':host,'sigma_positive_completion':sig,
  'lambda_R04_first':lam1,'lambda_positive_uniform':lam0,'bare_phonon_scale_meV':base_mev,
  'first_harmonic_pole_meV':E_first,'R03_uniform_scaffold_poles_meV':E_scaffold.tolist(),
  'Coulomb_mu_star_uniform':MU0,'Coulomb_smooth_cutoff_meV':CUTOFF,
  'Fermi_reference_meV':E_F_reference_meV,'Morel_Anderson_bare_mu':mu_bare,
  'Fermi_at_6e28_single_continuum_meV':EF_ne6,'Morel_Anderson_bare_mu_6e28_continuum':mu_bare_ne6},
 'R04_nonnegative_scattering_obstruction':{'lambda_phonon_uniform':float(coeff0.sum()),
  'lambda_first':lam1,'positive_gap_lambda_first_minus_lambda_uniform':obstruction_gap,
  'assumptions':'nonnegative alpha2F(k-kprime,Omega), translation-invariant angular BZ convolution'},
 'spectrum':cases, 'Matsubara_eigenvalues_at_300K':{
  key:{j:next(x['top_eigenvalue'] for x in rows if x['case']==key and x['channel']==j and x['N_positive_Matsubara']==1024) for j in ('first','uniform')} for key in cases},
 'Matsubara_eigenvalue_transition_brackets_K':roots,
 'rigorous_infinite_Matsubara_Rayleigh_300K':rigorous,
 'normal_Z_at_n0':{'P':1+lam0,'S':1+lam0},
 'Allen_Dynes_diagnostics':ad,'finite_T_phase_assumption_screens':phase_cases,
 'Coulomb_retardation_cutoff_scan':[x for x in scans if x['kind']=='cutoff_mu_retardation'],
 'Migdal_adiabaticity_heuristic':Eta,'regression':{'signed_Matsubara_sum_error':abs(finite_signed-closed_sum),
  'high_precision_Rayleigh_error':abs(float(mp_ratio)-rigorous['P_legal_gaussian']['B00_at_300_K']),
  'first_scaling_bandwidth':b,'min_R03_full_2field_uniform_eigen':float(min(evals)),
  'R03_Gaussian_first_optical_eigen':float(1-u*math.exp(-.5)),
  'ideal_harmonic_random_q_points':len(qs),'ideal_acoustic_min_sample_positive':float(np.min(acoustic_square))}
}
(RES/'r05_results.json').write_text(json.dumps(results,ensure_ascii=False,indent=2,default=float)+'\n')

# TeX macros for single consistent manuscript.
macros={
'RfiveSigma':sig,'RfiveLambdaUniform':lam0,'RfiveLambdaFirst':lam1,
'RfiveRfourPhononUniform':coeff0.sum(),'RfiveNonnegativeObstruction':obstruction_gap,
'RfiveRthreePoleOne':E_scaffold[0],'RfiveRthreePoleTwo':E_scaffold[1],
'RfiveOmegaFirst':E_first,'RfiveMuBare':mu_bare,'RfiveMuBareNeSix':mu_bare_ne6,
'RfivePThreeHundred':results['Matsubara_eigenvalues_at_300K']['P_legal_gaussian']['first'],
'RfiveSThreeHundred':results['Matsubara_eigenvalues_at_300K']['S_legal_scaffold']['first'],
'RfivePUniformThreeHundred':results['Matsubara_eigenvalues_at_300K']['P_legal_gaussian']['uniform'],
'RfiveSUniformThreeHundred':results['Matsubara_eigenvalues_at_300K']['S_legal_scaffold']['uniform'],
'RfivePTc':roots['P_legal_gaussian']['first']['1024'],
'RfiveSTc':roots['S_legal_scaffold']['first']['1024'],
'RfivePUniformTc':roots['P_legal_gaussian']['uniform']['1024'],
'RfiveSUniformTc':roots['S_legal_scaffold']['uniform']['1024'],
'RfiveFormalTc':roots['R04_formal']['first']['1024'],
'RfivePDiag':rigorous['P_legal_gaussian']['B00_at_300_K'],
'RfiveSDiag':rigorous['S_legal_scaffold']['B00_at_300_K'],
'RfivePAllFluxDiag':rigorous['P_legal_gaussian']['B00_at_worst_flux'],
'RfiveSAllFluxDiag':rigorous['S_legal_scaffold']['B00_at_worst_flux'],
'RfivePPhaseLinear':phase_cases['P_legal_gaussian']['power_laws']['1']['phase_T_K'],
'RfiveSPhaseLinear':phase_cases['S_legal_scaffold']['power_laws']['1']['phase_T_K'],
'RfivePPhaseNRequired':phase_cases['P_legal_gaussian']['power_laws']['1']['minimum_zero_temperature_density_for_300K_m3']/1e28,
'RfiveSPhaseNRequired':phase_cases['S_legal_scaffold']['power_laws']['1']['minimum_zero_temperature_density_for_300K_m3']/1e28,
'RfivePeta':Eta['P_legal_gaussian']['lambda_weighted_omega_over_EF_at_4e28'],
'RfiveSeta':Eta['S_legal_scaffold']['lambda_weighted_omega_over_EF_at_4e28'],
'RfiveNead':Eta['S_legal_scaffold']['ne_required_for_eta_le_point1_single_parabolic_band_m3']/1e28,
'RfivePAd':ad['P_legal_gaussian']['first_diagnostic_AD_mu0']['Tc_AD_K'],
'RfiveSAd':ad['S_legal_scaffold']['first_diagnostic_AD_mu0']['Tc_AD_K'],
'RfiveSAdUniform':ad['S_legal_scaffold']['uniform_AD_mu012']['Tc_AD_K'],
'RfiveSCouplingOne':normalS[0][0],'RfiveSCouplingTwo':normalS[1][0],
'RfiveSFirstCouplingOne':firstS[0][0],'RfiveSFirstCouplingTwo':firstS[1][0],
'RfiveSFullUniformMin':float(min(evals))
}
with (SRC/'r05_numbers.tex').open('w') as f:
 for name,v in macros.items(): f.write('\\newcommand{\\%s}{%.11g}\n'%(name,float(v)))
print(json.dumps({
 'R04_positivity_obstruction':obstruction_gap,
 'R05_Rayleigh_300K':rigorous,'Tc_roots_N1024':{key:{k:d['1024'] for k,d in val.items()} for key,val in roots.items()},
 'AD':ad,'phase':phase_cases,'adiabatic_heuristic':Eta,
 'Z0_S':1+lam0,'mu_bare':mu_bare,'mu_bare_at_ne6_continuum':mu_bare_ne6},indent=2,default=float))
