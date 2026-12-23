#!/usr/bin/env python3
"""R01 GTSM room-temperature superconductivity: reproducible toy-model checks.

All numerical outputs are screening-model computations, NOT first-principles
predictions of any material or a demonstration of superconductivity.
"""
import json
import csv
from pathlib import Path
import numpy as np
from scipy import constants as co
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch

ROOT=Path(__file__).resolve().parent.parent
FIG=ROOT/'figures'; RES=ROOT/'results'
FIG.mkdir(parents=True,exist_ok=True);RES.mkdir(parents=True,exist_ok=True)
MU=0.12
OMEGA=150.0  # meV
A=0.4e-9    # m, assumed phase-lattice spacing
MB=co.m_e    # assumed bare effective mass
KXY=2.2017   # benchmark isotropic 3D nearest-neighbor XY Tc/J
SIG=.25     # dimensionless angular width of torus heat kernel
LPLUS=2.5;LMINUS=2.51;MUPLUS=.12;MUMINUS=.12
R=50.e-9
XI=10.e-9
RHO=XI/R


def allen_dynes(lam, omega_mev=OMEGA, mu=MU, shape=1.0):
    """Allen-Dynes screening formula. narrow-mode shape=omega2/omegalog=1."""
    x=np.asarray(lam,dtype=float)
    den=x-mu*(1+.62*x)
    safe=np.where(den>0,den,1)
    l1=2.46*(1+3.8*mu)
    l2=1.82*(1+6.3*mu)*shape
    f1=(1+(x/l1)**1.5)**(1/3)
    f2=1+(shape-1)*x*x/(x*x+l2*l2)
    raw=f1*f2*(omega_mev*1e-3*co.e/co.k)/1.2*np.exp(-1.04*(1+x)/safe)
    return np.where(den>0,raw,0.)


def phase_tc(lam, n, lattice_spacing=A, bare_mass=MB):
    return (KXY*co.hbar**2*n*lattice_spacing / (4*bare_mass*co.k*(1+np.asarray(lam))))


def optimum_at_n(n):
    la=brentq(lambda v:allen_dynes(v)-phase_tc(v,n),.8,8.,xtol=1e-13)
    return la,float(allen_dynes(la))


def gap_kernel_eigen(lam,mu,sigma):
    return max(lam-mu,lam*np.exp(-.5*sigma**2))


def d_to_lattice(phi,shift):
    return abs(phi-shift-round(phi-shift))


def top_eigen(phi,lam,mu,shift):
    q=gap_kernel_eigen(lam,mu,SIG)
    return q*np.exp(-.5*RHO**2*d_to_lattice(phi,shift)**2)

lambdareq=brentq(lambda z:allen_dynes(z)-300,1.0,5.0,xtol=1e-13)
ncrit=300*4*MB*co.k*(1+lambdareq)/(KXY*co.hbar**2*A)
optim=optimum_at_n(5e27)
phi0=co.h/(2*co.e)
b_half=phi0/(2*np.pi*R**2)
barrier_eV=(co.k*300/co.e)*np.log(1e13*365.25*24*3600/(-np.log(.99)))
print('lambda_req',lambdareq, 'ncrit',ncrit)
print('opt at 5e27',optim, 'half flux B',b_half, 'barrier',barrier_eV)

# Unit-tested analytic derivatives and topological eigenvalues.
def topological_eval(phi):
    return (top_eigen(phi,LPLUS,MUPLUS,0.0),top_eigen(phi,LMINUS,MUMINUS,0.5))

# Direct numerical action of the T^3 heat kernel on sampled wavefunctions.
nk=18
x=2*np.pi*np.arange(nk)/nk
kx,ky,kz=np.meshgrid(x,x,x,indexing='ij')
orders=np.fft.fftfreq(nk)*nk
nx,ny,nz=np.meshgrid(orders,orders,orders,indexing='ij')
mag=np.exp(-SIG**2*(nx**2+ny**2+nz**2)/2)

def act_on_momentum(f, lam, mu):
    Fourier=np.fft.fftn(f)
    lambdas=lam*mag.copy();lambdas[0,0,0]-=mu
    return np.fft.ifftn(Fourier*lambdas)

constant=np.ones((nk,nk,nk), dtype=complex)
coskx=np.cos(kx).astype(complex)
num_e0=np.vdot(constant,act_on_momentum(constant,LPLUS,MUPLUS))/np.vdot(constant,constant)
num_e1=np.vdot(coskx,act_on_momentum(coskx,LPLUS,MUPLUS))/np.vdot(coskx,coskx)
assert abs(num_e0-(LPLUS-MUPLUS))<1e-12
assert abs(num_e1-LPLUS*np.exp(-SIG**2/2))<1e-12

# Full 4D tensor-product spectral action, including twisted boundary, tested
# on exact eigenfunctions in a finite Fourier representation.
nt=64
th=2*np.pi*np.arange(nt)/nt
p=np.fft.fftfreq(nt)*nt

def full_op(f, lam, mu, theta_shift, phi):
    # T^3 momentum heat convolution followed by rank-one Coulomb projection.
    fftk=np.fft.fftn(f,axes=(0,1,2))
    weights=(lam*mag-mu*(nx==0)*(ny==0)*(nz==0))[:,:,:,None]
    ans=np.fft.ifftn(fftk*weights,axes=(0,1,2))
    # Bloch shift under swapping two channels at a full torus traversal.
    periodic=ans*np.exp(-1j*theta_shift*th)[None,None,None,:]
    ft=np.fft.fft(periodic,axis=3)
    spec=np.exp(-.5*RHO**2*(p+theta_shift-phi)**2)
    return np.fft.ifft(ft*spec[None,None,None,:],axis=3)*np.exp(1j*theta_shift*th)[None,None,None,:]

checks=[]
for shift,lam,mu,flux in [(0,LPLUS,MUPLUS,0),(.5,LMINUS,MUMINUS,0),(.5,LMINUS,MUMINUS,.5),(0,LPLUS,MUPLUS,.5)]:
    f=coskx[:,:,:,None]*np.exp(1j*shift*th)[None,None,None,:]
    exact=lam*np.exp(-SIG**2/2)*np.exp(-.5*RHO**2*(shift-flux)**2)
    err=np.linalg.norm(full_op(f,lam,mu,shift,flux)-exact*f)/np.linalg.norm(f)
    checks.append({'shift':shift,'lambda':lam,'flux_phi0':flux,'expected_eigen':exact,'relative_residual':err})
    assert err<1e-12

n_values=np.array([4e27,5e27,5.1e27,5.5e27,6e27,8e27])
rows=[]
for n in n_values:
    opt_lam,opt_T=optimum_at_n(n)
    rows.append({'superfluid_density_m-3':float(n),'optimal_lambda':opt_lam,'screened_transition_K':opt_T})

omegas=[90,100,120,130,140,150,160,180]
reqs=[]
for o in omegas:
    r=brentq(lambda z:allen_dynes(z,o,MU)-300,0.5,10)
    reqs.append({'omega_log_meV':o,'required_lambda_for_pair_300K':r})

# Pairing-channel switch under flux is possible without increasing bulk gap.
fluxes=np.linspace(0,1,1001)
Eplus=np.array([top_eigen(x,LPLUS,MUPLUS,0) for x in fluxes]);Eminus=np.array([top_eigen(x,LMINUS,MUMINUS,.5) for x in fluxes])
assert Eplus[0]>Eminus[0] and Eminus[500]>Eplus[500]
flux_cross=.25 + 2./RHO**2*np.log(gap_kernel_eigen(LPLUS,MUPLUS,SIG)/gap_kernel_eigen(LMINUS,MUMINUS,SIG))
assert 0<flux_cross<.5
assert abs(top_eigen(flux_cross,LPLUS,MUPLUS,0)-top_eigen(flux_cross,LMINUS,MUMINUS,.5))<1e-12
mu_cases=[]
for mustar in [.08,.10,.12,.15,.20]:
    req_mu=brentq(lambda z:allen_dynes(z,OMEGA,mustar)-300,.5,12.)
    mu_cases.append({'mu_star':mustar,'lambda_required_300K':req_mu})
with open(RES/'coulomb_sensitivity.csv','w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=mu_cases[0].keys());w.writeheader();w.writerows(mu_cases)

with open(RES/'density_optimum.csv','w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
with open(RES/'omega_threshold.csv','w',newline='') as h:
    w=csv.DictWriter(h,fieldnames=reqs[0].keys());w.writeheader();w.writerows(reqs)

report={
 'classification':'conditional model, no predicted/verified actual room-pressure superconductor',
 'constants':{'kB_J_per_K':co.k,'hbar_J_s':co.hbar,'electron_mass_kg':co.m_e,'flux_quantum_Wb':phi0},
 'assumptions':{'omega_log_meV':OMEGA,'mu_star':MU,'omega2_over_omegalog':1,'XY_coupling_ratio':KXY,'a_m':A,'bare_mass_electron_masses':1,'sigma':SIG,'R_m':R,'xi_m':XI,'lambda_plus':LPLUS,'lambda_minus':LMINUS},
 'metrics':{'lambda_pair_300K':lambdareq,'n_min_for_two_bottlenecks_300K_per_m3':ncrit,
            'optimal_lambda_at_n5e27':optim[0],'optimal_TC_K_at_n5e27':optim[1],
            'Tpair_lam2p5_K':float(allen_dynes(2.5)),
            'Tphase_lam2p5_n5e27_K':float(phase_tc(2.5,5e27)),
            'Tpair_lam2p5_n6e27_K':float(allen_dynes(2.5)),
            'Tphase_lam2p5_n6e27_K':float(phase_tc(2.5,6e27)),
            'B_at_half_flux_T':b_half,'arrhenius_99pct_one_site_one_year_eV':barrier_eV,
            'kernel_plus_eig0':float(Eplus[0]),'kernel_minus_eig0':float(Eminus[0]),
            'kernel_plus_eig_half':float(Eplus[500]),'kernel_minus_eig_half':float(Eminus[500]),
            'flux_sector_crossing_phi0_units':float(flux_cross),
            'rank_one_coulomb_bypass_gain_pct':100.*(LPLUS*np.exp(-SIG**2/2)/(LPLUS-MUPLUS)-1.),
            'numerical_zero_mode':float(np.real(num_e0)),'numerical_first_even_mode':float(np.real(num_e1))},
 'fft_residual_checks':checks,
 'density_optimum':rows,
 'omega_threshold':reqs,
 'mu_sensitivity':mu_cases,
}
with open(RES/'computed_results.json','w') as h:json.dump(report,h,indent=2)

# Include LaTeX macros automatically generated from exact recorded numerical data.
with open(ROOT/'src'/'numbers.tex','w') as h:
    vars={
        'PairThreshold':f'{lambdareq:.6f}',
        'DensityThreshold':f'{ncrit/1e27:.6f}',
        'OptLambda':f'{optim[0]:.6f}',
        'OptTc':f'{optim[1]:.6f}',
        'TcPairReference':f'{allen_dynes(2.5):.3f}',
        'TcPhaseReference':f'{phase_tc(2.5,5e27):.3f}',
        'FluxField':f'{b_half:.6f}',
        'Barrier':f'{barrier_eV:.6f}',
        'PlusZero':f'{Eplus[0]:.6f}',
        'MinusZero':f'{Eminus[0]:.6f}',
        'PlusHalf':f'{Eplus[500]:.6f}',
        'MinusHalf':f'{Eminus[500]:.6f}',
        'FFTError':f'{max(x["relative_residual"] for x in checks):.2e}',
        'CrossingFlux':f'{flux_cross:.6f}',
        'BypassGain':f'{100.*(LPLUS*np.exp(-SIG**2/2)/(LPLUS-MUPLUS)-1.):.4f}'
    }
    for key,val in vars.items():h.write('\\newcommand{\\'+key+'}{'+val+'}\n')

# Figure A: conditional screening with material scales.
fig,ax=plt.subplots(figsize=(7.8,4.8))
ls=np.linspace(1.5,3.5,380)
ax.plot(ls,allen_dynes(ls),lw=2.4,label='Pairing scale, Allen-Dynes (screening)')
for n,style in [(5e27,'--'),(6e27,'-.')]:
    ax.plot(ls,phase_tc(ls,n),style,lw=2,label=r'3D XY phase scale, $n_s=%.1f\times10^{27}$ m$^{-3}$'%(n/1e27))
ax.axhline(300,color='gray',ls=':',lw=1.4)
ax.plot([optim[0]],[optim[1]],'o',ms=6)
ax.set(xlabel=r'Electron-phonon coupling $\lambda$',ylabel='Temperature (K)',ylim=(190,460),xlim=(1.5,3.5))
ax.text(2.55,304,'300 K',fontsize=9,va='bottom',color='gray')
ax.legend(fontsize=8,loc='lower right',frameon=False)
ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(FIG/'pairing_vs_phase.pdf');fig.savefig(FIG/'pairing_vs_phase.png',dpi=170);plt.close(fig)

# Figure B: topological switch in the two channel holonomy sectors.
fig,ax=plt.subplots(figsize=(7.8,4.3))
ax.plot(fluxes,Eplus,lw=2.4,label=r'$+$ holonomy (periodic)')
ax.plot(fluxes,Eminus,lw=2.4,label=r'$-$ holonomy (antiperiodic)')
ax.axvline(.5,color='gray',ls=':',lw=1)
ax.set(xlabel=r'Flux $\Phi/\Phi_0$',ylabel='Leading pairing-kernel eigenvalue',xlim=(0,1))
ax.legend(loc='upper left',fontsize=9,frameon=False)
ax.grid(alpha=.2)
fig.tight_layout();fig.savefig(FIG/'holonomy_flux_spectrum.pdf');fig.savefig(FIG/'holonomy_flux_spectrum.png',dpi=170);plt.close(fig)

# Figure C: conceptual circuit / specimen architecture (not a fabricated device).
fig=plt.figure(figsize=(10.2,4.4));ax=fig.add_axes([.02,.04,.96,.91]);ax.set_xlim(0,10);ax.set_ylim(0,4.4);ax.axis('off')
blockdata=[(.25,'Gaussian', 'Momentum-dependent\nphonon coupling'),(2.66,r'$T^3$', 'Periodic crystal\nmomentum and phases'),(5.07,'Solid torus','Ring transport\nand flux sensing'),(7.48,'Mobius holonomy','Paired-channel\nmode exchange')]
for xp,title,subtitle in blockdata:
    bx=FancyBboxPatch((xp,.8),2.24,2.75,boxstyle='round,pad=.08',linewidth=1.2,edgecolor='#334155',facecolor='#F4F8FA')
    ax.add_patch(bx)
    ax.text(xp+1.12,3.05,title,ha='center',va='center',fontsize=12,weight='bold')
    ax.text(xp+1.12,1.26,subtitle,ha='center',va='center',fontsize=9)
    if xp<7:
        ax.add_patch(FancyArrowPatch((xp+2.24,2.18),(xp+2.42,2.18),arrowstyle='-|>',mutation_scale=12,color='#475569'))
# Gaussian pulse curve
xx=np.linspace(.55,2.16,100);yy=np.exp(-((xx-1.36)/.33)**2)
ax.plot(xx,1.97+.56*yy,lw=2)
# T3 circles
for xc,yc in [(3.33,2.29),(3.72,2.46),(4.10,2.29)]:ax.add_patch(Circle((xc,yc),.22,fill=False,lw=1.6))
# torus rings
for rad,lw in [(.63,1.6),(.39,1.5)]:ax.add_patch(Circle((6.19,2.4),rad,fill=False,lw=lw))
ax.add_patch(FancyArrowPatch((6.5,2.65),(6.5,2.20),arrowstyle='->',mutation_scale=12,color='#2563EB'))
# exchanged paths
ax.plot([7.88,9.31],[2.4,2.4],color='#2563EB',lw=2)
ax.plot([7.88,9.31],[2.13,2.13],color='#DC2626',lw=2)
ax.plot([9.12,9.4],[2.4,2.13],color='#2563EB',lw=1.2,ls='--')
ax.plot([9.12,9.4],[2.13,2.4],color='#DC2626',lw=1.2,ls='--')
ax.text(5.,.38,'One operator: $[\\lambda G_\\sigma-\\mu^* P_0]\\otimes\\exp[-\\rho^2(-i\\partial_\\theta-\\phi)^2/2]$',ha='center',fontsize=11)
fig.savefig(FIG/'four_tool_architecture.pdf');fig.savefig(FIG/'four_tool_architecture.png',dpi=160);plt.close(fig)

# Figure D: n-vs-lambda '300K feasible' is strictly conditional within screening model.
xx=np.linspace(1.4,3.8,190)
yy=np.linspace(3.5,8.0,180)
X,Y=np.meshgrid(xx,yy)
T=np.minimum(allen_dynes(X),phase_tc(X,Y*1e27))
fig,ax=plt.subplots(figsize=(7.8,4.6))
im=ax.contourf(X,Y,T,levels=np.linspace(190,390,21),cmap='viridis',extend='both')
cs=ax.contour(X,Y,T,levels=[250,300,330],colors='white',linewidths=1.1)
ax.clabel(cs,fmt='%d K',fontsize=8)
ax.plot([lambdareq],[ncrit/1e27],'o',color='red',markersize=7)
ax.set(xlabel=r'Coupling $\lambda$',ylabel=r'$n_s$ ($10^{27}$ m$^{-3}$)')
cb=fig.colorbar(im,ax=ax,label='Screened min(pair, phase) temperature (K)')
fig.tight_layout();fig.savefig(FIG/'screening_map.pdf');fig.savefig(FIG/'screening_map.png',dpi=170);plt.close(fig)

print(json.dumps(report['metrics'],indent=2))
print('Max relative FFT eigen residual', max(x['relative_residual'] for x in checks))
