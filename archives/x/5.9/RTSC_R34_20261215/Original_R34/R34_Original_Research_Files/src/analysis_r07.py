#!/usr/bin/env python3
"""R07: common microscopic electron/ionic Hamiltonian, exact BO quadratic
Lindhard screening, Gaussian pairing Rayleigh certificate on a nonuniform
Fermi weight, and a quantitative bare-phonon stiffness trade-off.
All outputs are mathematical/finite-temperature reduced-model diagnostics,
not a material-specific ab initio or experimental superconductivity result.
"""
from pathlib import Path
import json, math, csv
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'results'; FIG=ROOT/'figures'; SRC=ROOT/'src'
for p in [RES,FIG]:p.mkdir(parents=True,exist_ok=True)
old=json.loads((RES/'r05_results.json').read_text())
SP=np.asarray(old['spectrum']['S_legal_scaffold']['normal'],dtype=float)
E=SP[:,1]/1000 # eV
GAMMA_REF=SP[:,0]
SIGMA_REF=0.25
B=3
A=0.4e-9
T=300.
T_HOP=0.8 # eV
KT=8.617333262145e-5*T # eV
N_CELL=3.84
SIGMA_MAIN=0.5
CUTOFF_OLD=800.
H_MIN=math.exp(-0.2**2/32)
nu=2*math.pi*KT

def freq(spec, ell):
    return float(sum(g*e*e/(e*e+(nu*ell)**2) for g,e in spec))

def h0(sigma):
    M=max(35,int(math.ceil(16./sigma)))
    x=np.arange(-M,M+1,dtype=float)
    return float(np.exp(-0.5*(sigma*x)**2).sum()**3)

def ht(sigma, q):
    M=max(35,int(math.ceil(16./sigma)))
    k=np.arange(1,M+1)
    f=np.exp(-0.5*sigma*sigma*k*k)
    return float(np.prod([1+2*np.dot(f,np.cos(k*angle)) for angle in q]))

def gams(sigma):
    return GAMMA_REF*np.exp((sigma*sigma-SIGMA_REF**2)/2)

def witness(sigma):
    gg=gams(sigma)
    return math.exp(-.5*sigma*sigma)*(freq(zip(gg,E),0)+freq(zip(gg,E),1))/(1+gg.sum())

def bare_matrix_at_q0(sigma):
    gg=gams(sigma)
    v=E*np.sqrt(gg)
    return np.diag(E**2)+2*h0(sigma)*np.outer(v,v)

def maxbare(sigma):
    return math.sqrt(float(np.linalg.eigvalsh(bare_matrix_at_q0(sigma))[-1]))

critical=brentq(lambda s:witness(s)-1,.25,1,xtol=1e-14)
critical_all_flux=brentq(lambda s:H_MIN*witness(s)-1,.25,1,xtol=1e-14)
assert .5<critical_all_flux<critical<.6

# The model band epsilon(k)=-2t[cos(4kx)+cos(ky)+cos(kz)]. It is
# three-dimensional with nonzero group velocities in all directions and exact
# kx -> kx+pi/2 Fermi-weight symmetry. Four independent x-sublattices exist:
# this is a deliberate mathematical construction, not an identified compound.
def mesh(N):
    k=2*np.pi*np.arange(N)/N-np.pi
    c4=np.cos(4*k)[:,None,None]
    cy=np.cos(k)[None,:,None]
    cz=np.cos(k)[None,None,:]
    return k, -2*T_HOP*(c4+cy+cz)

def fermi_data(N):
    k,eps=mesh(N)
    target=N_CELL/(2*B)
    mu=brentq(lambda m: float(expit((m-eps)/KT).mean()-target),-5,5,xtol=3e-14)
    f=expit((mu-eps)/KT)
    deriv=f*(1-f)/KT # -df/de
    NF=B*deriv.mean() # per spin per cell per eV
    w=deriv/deriv.mean() # Haar normalized, integral=1
    return k,eps,mu,f,NF,w

def compute_finite_N(N,sigma):
    k,eps,mu,f,NF,w=fermi_data(N)
    # Fourier grid method for periodic heat convolution; fftfreq gives exact
    # integer Fourier modes on equispaced k mesh.
    fft_index=np.fft.fftfreq(N)*N
    modes=(fft_index[:,None,None]**2+fft_index[None,:,None]**2+fft_index[None,None,:]**2)
    heat=np.exp(-.5*sigma*sigma*modes)
    convw=np.fft.ifftn(np.fft.fftn(w)*heat).real
    ux=np.cos(k)[:,None,None]
    uw=w*ux
    convuw=np.fft.ifftn(np.fft.fftn(uw)*heat).real
    S=float(np.mean(w*convw))
    A=float(np.mean(w*ux*ux))
    weightedC=float(np.mean(w*ux*ux*convw))
    num=float(np.mean(uw*convuw))
    gg=gams(sigma)
    Lsum=freq(zip(gg,E),0)+freq(zip(gg,E),1)
    rayleigh=Lsum*num/(A+gg.sum()*weightedC)
    bound=witness(sigma)
    residuals={'A_minus_half':A-.5,
               'weightedC_minus_Sover2':weightedC-S/2,
               'num_minus_bSover2':num-.5*math.exp(-.5*sigma*sigma)*S}
    assert abs(residuals['A_minus_half'])<1e-11
    assert abs(residuals['weightedC_minus_Sover2'])<1e-11
    assert residuals['num_minus_bSover2']>-3e-11
    assert S>=1-1e-11 and rayleigh>=bound-3e-10
    return dict(N=N,mu_eV=mu,DOS_per_spin_per_cell_per_eV=NF,
                chi_qto0_inv_eV=2*NF,S=S,A=A,
                pairing_Rayleigh_300K=rayleigh,analytic_lower_bound=bound,
                fixed_Z0_min=float((1+gg.sum()*convw).min()),
                fixed_Z0_max=float((1+gg.sum()*convw).max()),
                error=residuals)

# Finite-temperature static electronic susceptibility calculated from the SAME
# three-band electron dispersion. A split-occupancy difference quotient is
# nonnegative by monotonicity of the Fermi function. Positivity is analytic.
def susceptibility(q,N=64):
    k,eps,mu,f,NF,w=fermi_data(N)
    cx=np.cos(4*(k+q[0]))[:,None,None]
    cy=np.cos(k+q[1])[None,:,None]
    cz=np.cos(k+q[2])[None,None,:]
    epsp=-2*T_HOP*(cx+cy+cz)
    fnew=expit((mu-epsp)/KT)
    de=epsp-eps
    ratio=np.divide(f-fnew,de,out=np.zeros_like(de),where=np.abs(de)>1e-8)
    mid=.5*(eps+epsp)
    fm=expit((mu-mid)/KT)
    deriv=fm*(1-fm)/KT
    ratio=np.where(np.abs(de)<=1e-8,deriv,ratio)
    chi=2*B*float(ratio.mean())
    assert chi>=0
    return chi,NF

def bare_matrix(sigma,q,chi,NF):
    gg=gams(sigma)
    h=E*np.sqrt(gg*ht(sigma,q)/NF)
    kb=np.diag(E**2)+chi*np.outer(h,h)
    screened=kb-chi*np.outer(h,h)
    assert np.max(np.abs(screened-np.diag(E**2)))<2e-12
    return kb,h

spectrum_refs={'R05_uniform_two_poles':SP.tolist(),
               'R05_first_fourier_two_poles':[[float(g*math.exp(-SIGMA_REF**2/2)),float(e*1000)] for g,e in zip(GAMMA_REF,E)]}
finite={}
for sig in [SIGMA_REF,SIGMA_MAIN]:
    finite[str(sig)]=[compute_finite_N(n,sig) for n in [48,64,96,128]]

qpath=[]
for q in [0.,0.025,0.05,0.10,0.20,0.30,0.50,0.70,1.0,1.5,2.0,math.pi]:
    chi,nf=susceptibility((q,0.,0.),64)
    kbare,h=bare_matrix(SIGMA_MAIN,(q,0.,0.),chi,nf)
    qpath.append(dict(qx=q,chi_inv_eV=chi,heat_transfer=ht(SIGMA_MAIN,(q,0.,0.)),
                      bare_max_eV=float(math.sqrt(np.linalg.eigvalsh(kbare)[-1])),
                      bare_min_eV=float(math.sqrt(np.linalg.eigvalsh(kbare)[0])),
                      screen_matrix_residual_eV2=float(np.max(np.abs(kbare-chi*np.outer(h,h)-np.diag(E**2))))))

scan=[]
for s in np.linspace(.18,.95,260):
    scan.append([float(s),witness(float(s)),H_MIN*witness(float(s)),maxbare(float(s)),h0(float(s))])

# Certified analytic lower bound on maximum bare optical energy for ANY
# 0<sigma<=sigma_critical satisfying this fixed-spectrum one-frequency witness.
# Poisson summation: H_sigma(0)>=(sqrt(2pi)/sigma)^3. Since
# d/dsigma[exp(sigma^2/2)/sigma^3]<0 for sigma<sqrt(3),
# the rank-one bare matrix dominates the explicit bound at sigma_critical.
f_lower=(math.sqrt(2*math.pi)/critical)**3 * math.exp((critical**2-SIGMA_REF**2)/2)
v=E*np.sqrt(GAMMA_REF)
K_lower=np.diag(E**2)+2*f_lower*np.outer(v,v)
uniform_energy_lower=float(math.sqrt(np.linalg.eigvalsh(K_lower)[-1]))
assert maxbare(critical)+1e-6>=uniform_energy_lower
assert all(maxbare(s)>=uniform_energy_lower-1e-9 for s in np.linspace(.15,critical,35))

out=dict(scope='One specified 3-band finite-temperature electron-ion lattice Hamiltonian; exact static quadratic BO Hessian; finite-Fermi-weight Matsubara reduction. Not an identified ambient-pressure compound, no exact many-body Tc.',
    input=dict(T_K=T,a_m=A,three_band_hopping_eV=T_HOP,electrons_per_cell=N_CELL,sigma_R05=SIGMA_REF,sigma_new=SIGMA_MAIN,phonon_energy_meV=(E*1000).tolist(),gamma_R05=GAMMA_REF.tolist(),engineered_holonomy_min=H_MIN),
    theorem=dict(first_Matsubara_witness_R05=witness(SIGMA_REF),first_Matsubara_witness_new=witness(SIGMA_MAIN),worst_flux_lower_bound_new=H_MIN*witness(SIGMA_MAIN),
                 sigma_300K_witness_critical=critical,sigma_all_flux_witness_critical=critical_all_flux,
                 theta_H_qzero_R05=h0(SIGMA_REF),theta_H_qzero_new=h0(SIGMA_MAIN),
                 bare_max_eV_R05=maxbare(SIGMA_REF),bare_max_eV_new=maxbare(SIGMA_MAIN),
                 bare_max_eV_at_critical=maxbare(critical),rigorous_uniform_lower_bound_bare_max_eV=uniform_energy_lower,
                 bare_frequency_reduction_fraction=1-maxbare(SIGMA_MAIN)/maxbare(SIGMA_REF)),
    lattice=finite,forward_path=qpath,
    caveats=['Static grand-canonical BO Hessian is exact only through quadratic order for noninteracting reference electrons. Higher order and T-dependence remain.',
             'Bare ionic Hessian is explicitly reverse-designed from a static electronic bubble; it is nonlocal and may require unrealistic multi-eV bare optical energy.',
             'Pairing theorem is for the prescribed Fermi-weight/Migdal-Eliashberg reduction with frozen normal Z(k,n), not a direct exact theorem about the original interacting electron-ion Hamiltonian.',
             'The 4th-neighbor kx hopping makes four interpenetrating connected x-sublattices and is not a chemically demonstrated crystal.',
             'Solid-torus/Mobius affect finite-size gauge boundary sectors; they do not raise thermodynamic bulk Tc.'])
(RES/'r07_results.json').write_text(json.dumps(out,indent=2),encoding='utf8')
with (RES/'r07_sigma_tradeoff.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['sigma','rayleigh_analytic','worst_holonomy_rayleigh','bare_max_eV','gaussian_H_q0']);writer.writerows(scan)
with (RES/'r07_fermi_weight_convergence.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['sigma','Nk','mu_eV','N_F_per_spin_per_cell_per_eV','S','full_3D_Rayleigh','rigorous_lower_bound','Z0_min','Z0_max'])
    for sig,vv in finite.items():
        for v in vv:writer.writerow([sig,v['N'],v['mu_eV'],v['DOS_per_spin_per_cell_per_eV'],v['S'],v['pairing_Rayleigh_300K'],v['analytic_lower_bound'],v['fixed_Z0_min'],v['fixed_Z0_max']])
with (RES/'r07_forward_susceptibility.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['q_x_rad','chi_eV_inverse','H_sigma_q','largest_bare_frequency_eV','smallest_bare_frequency_eV'])
    for v in qpath:writer.writerow([v['qx'],v['chi_inv_eV'],v['heat_transfer'],v['bare_max_eV'],v['bare_min_eV']])

fig,ax=plt.subplots(figsize=(8.2,4.6))
x=np.array(scan)
ax.plot(x[:,0],x[:,1],label='300 K Rayleigh certificate (periodic)',lw=2)
ax.plot(x[:,0],x[:,2],label='Worst engineered holonomy',lw=1.5,ls='--')
ax.axhline(1.,color='gray',ls=':',label='Nonlinear existence threshold')
ax.axvline(SIGMA_MAIN,color='gray',ls='-.',alpha=.65)
ax.set_xlabel('Gaussian width sigma (radians)')
ax.set_ylabel('Rigorous lower bound for linear pairing eigenvalue')
ax2=ax.twinx();ax2.plot(x[:,0],x[:,3],color='tab:red',lw=2,label='Required max bare phonon energy')
ax2.set_ylabel('Bare optical maximum (eV)')
l,h=ax.get_legend_handles_labels();l2,h2=ax2.get_legend_handles_labels()
ax.legend(l+l2,h+h2,fontsize=8,loc='upper right')
ax.set_title('R07: pairing certificate versus static ionic Hessian')
fig.tight_layout();fig.savefig(FIG/'r07_width_stability_tradeoff.pdf');fig.savefig(FIG/'r07_width_stability_tradeoff.png',dpi=170);plt.close(fig)

fig,ax=plt.subplots(figsize=(7.9,4.4))
a=np.array([v['qx'] for v in qpath]);bq=np.array([v['chi_inv_eV'] for v in qpath]);hvals=np.array([v['heat_transfer'] for v in qpath])
ax.plot(a,bq,label='Static band susceptibility (1/eV)',lw=2)
ax.set_xlabel('Momentum transfer qx (radians)')
ax.set_ylabel('Static Lindhard response (1/eV)')
ax2=ax.twinx();ax2.plot(a,np.array([v['bare_max_eV'] for v in qpath]),color='tab:red',label='Bare optical maximum (eV)')
ax2.set_ylabel('Required bare optical frequency scale (eV)')
ax.legend(loc='upper center');ax2.legend(loc='center right')
ax.set_title('R07: a single electronic band fixes the ionic feedback')
fig.tight_layout();fig.savefig(FIG/'r07_band_ionic_feedback.pdf');fig.savefig(FIG/'r07_band_ionic_feedback.png',dpi=170);plt.close(fig)

fig,ax=plt.subplots(figsize=(7.9,4.4))
for sig in [.25,.5]:
    vals=finite[str(sig)];n=np.array([v['N'] for v in vals]);r=np.array([v['pairing_Rayleigh_300K'] for v in vals]);
    ax.plot(n,r,'o-',label=f'3D weighted Rayleigh, sigma={sig}')
    ax.axhline(witness(sig),ls='--',lw=1,label=f'Exact all-grid lower bound, sigma={sig}')
ax.axhline(1.,color='gray',ls=':')
ax.set_xlabel('Nk per momentum axis')
ax.set_ylabel('Rayleigh quotient (300 K)')
ax.set_title('R07: nonuniform band weight and exact analytic witness')
ax.legend(fontsize=8)
fig.tight_layout();fig.savefig(FIG/'r07_weighted_fermi_witness.pdf');fig.savefig(FIG/'r07_weighted_fermi_witness.png',dpi=170);plt.close(fig)

# Integrate all numerical data into LaTex macros.
vals=[
 ('RsevenRefWitness',f'{witness(.25):.9f}'),
 ('RsevenHalfWitness',f'{witness(.5):.9f}'),
 ('RsevenWorstFlux',f'{H_MIN*witness(.5):.9f}'),
 ('RsevenCriticalWidth',f'{critical:.9f}'),
 ('RsevenWorstCritical',f'{critical_all_flux:.9f}'),
 ('RsevenOldHeat',f'{h0(.25):.6f}'),
 ('RsevenHalfHeat',f'{h0(.5):.6f}'),
 ('RsevenOldBare',f'{maxbare(.25):.6f}'),
 ('RsevenHalfBare',f'{maxbare(.5):.6f}'),
 ('RsevenBareCertified',f'{uniform_energy_lower:.6f}'),
 ('RsevenBareCritical',f'{maxbare(critical):.6f}'),
 ('RsevenBareReduction',f'{100*(1-maxbare(.5)/maxbare(.25)):.3f}'),
 ('RsevenMu',f'{finite[str(.5)][-1]["mu_eV"]:.6f}'),
 ('RsevenDos',f'{finite[str(.5)][-1]["DOS_per_spin_per_cell_per_eV"]:.6f}'),
 ('RsevenStaticChi',f'{2*finite[str(.5)][-1]["DOS_per_spin_per_cell_per_eV"]:.6f}'),
 ('RsevenMeasuredRayleigh',f'{finite[str(.5)][-1]["pairing_Rayleigh_300K"]:.8f}'),
 ('RsevenS',f'{finite[str(.5)][-1]["S"]:.6f}'),
 ('RsevenLzero',f'{freq(zip(gams(.5),E),0):.8f}'),
 ('RsevenLone',f'{freq(zip(gams(.5),E),1):.8f}'),
]
(SRC/'r07_numbers.tex').write_text('\n'.join('\\newcommand{\\%s}{%s}'%(key,v) for key,v in vals)+'\n',encoding='utf8')
print(json.dumps({'theorem':out['theorem'],'finite_grid':[finite[str(.5)][-1]],'qpath_first_last':[qpath[0],qpath[-1]]},indent=2))
