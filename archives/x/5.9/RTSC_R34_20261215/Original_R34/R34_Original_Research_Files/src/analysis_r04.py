#!/usr/bin/env python3
"""R04: exact Matsubara Schur response, harmonic inversion, and perturbation bounds.
All parameters are the declared hypothetical R03 model, NOT atomistic coefficients.
"""
from __future__ import annotations
import json, csv, math
from pathlib import Path
import numpy as np
from scipy.constants import Boltzmann, elementary_charge
from scipy.optimize import brentq
from numpy.polynomial import Polynomial as Poly
import mpmath as mp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'results'; FIG=ROOT/'figures'
RES.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
r03=json.loads((RES/'r03_computed_results.json').read_text())
r=r03['optimized_R03_hypothetical_witness']
lam=float(r['lambda_value']); sigma=1.0; b=math.exp(-sigma*sigma/2)
u=float(r['u']); k=float(r['k']); K=float(r['K']); m=1.0
mu=0.12; ob=260.; T=300.
d1=1-u*b; d0=1-u+k*K/(k+K)
dmin=d1; c=k+K; a=1-u
kbmev=Boltzmann/elementary_charge*1000.

# Exact dynamical uniform / first-even pairing eigenvalues.
def kappa(x:float,norm_sq:int):
    g=math.exp(-sigma*sigma*norm_sq/2)
    if norm_sq==0:
        den=a+k+x-k*k/(c+m*x)
        return u/den-mu
    den=1-u*g+x
    return u*g/den

def k0(x):return kappa(x,0)
def k1(x):return kappa(x,1)
def k2(x):return kappa(x,2)
def gap(x):return k1(x)-k0(x)

nu1=2*math.pi*kbmev*T/ob
x1T=nu1*nu1
assert np.isclose(k1(0),lam,rtol=4e-14)
assert np.isclose(k0(0),r['kappa_uniform'],rtol=1e-13)
assert k0(x1T)>k1(x1T)  # discovered frequency inversion

# Exact cubic numerator of k1(x)-k0(x), denominator positive for x >=0.
# P(x) = u*b*N(x)-u*(c+m*x? NO: host denominator c+m*x)*(d1+x)
#        +mu*(d1+x)*N(x).  m=1 here (equal inertial coefficients).
xx=Poly([0.,1.]); N=(Poly([a+k,1.0])*Poly([c,m]))-Poly([k*k])
P= u*b*N - u*Poly([c,m])*Poly([d1,1.0]) + mu*Poly([d1,1.0])*N
coeff=P.coef.tolist()
assert len(coeff)==4 and coeff[0]>0 and coeff[1]<0 and coeff[2]>0 and coeff[3]>0
roots=np.roots(coeff[::-1]); reals=sorted([float(z.real) for z in roots if abs(z.imag)<1e-10])
assert len(reals)==3 and reals[0]<0<reals[1]<reals[2]
ra,rb=reals[1:]
ra_ref=brentq(gap,.2,.4,xtol=1e-14)
rb_ref=brentq(gap,1.8,2.2,xtol=1e-14)
assert abs(ra-ra_ref)<1e-11 and abs(rb-rb_ref)<1e-11

# Independent 70 decimal verification (R03 double value treated as fixed decimal input).
mp.mp.dps=70
um=mp.mpf(str(u)); km=mp.mpf(str(k)); Km=mp.mpf(str(K)); bm=mp.exp(-mp.mpf('0.5'))
mm=mp.mpf('1'); mum=mp.mpf('0.12')
def gp_mp(x):
    dfirst=1-um*bm+x
    dflat=1-um+km+x-km*km/(km+Km+mm*x)
    return um*bm/dfirst-um/dflat+mum
xra=mp.findroot(gp_mp,(mp.mpf('.25'),mp.mpf('.29')))
xrb=mp.findroot(gp_mp,(mp.mpf('1.9'),mp.mpf('2.1')))
assert abs(float(xra)-ra)<1e-11 and abs(float(xrb)-rb)<1e-11

# Two-frequency fermionic Matsubara truncation: frequencies +/- pi k_B T,
# transfer 0 and +/-2pi k_B T, with positive symmetric (static+offdiag) blocks.
mat1=np.array([[k1(0),k1(x1T)],[k1(x1T),k1(0)]])
mat0=np.array([[k0(0),k0(x1T)],[k0(x1T),k0(0)]])
lam_two1=float(np.linalg.eigvalsh(mat1)[-1]); lam_two0=float(np.linalg.eigvalsh(mat0)[-1])
assert np.isclose(lam_two1,k1(0)+k1(x1T),rtol=1e-14)
assert lam_two1>lam_two0 # full 2-frequency preference DOES NOT invert.

# Arbitrary optical anisotropy robust sufficient radius.
Delta=k1(0)-max(k0(0),k2(0))
assert abs(Delta-r['kappa_gap'])<1e-12
eps_crit=Delta*dmin*dmin/(2*u+Delta*dmin)
assert eps_crit>0 and eps_crit<dmin

# Real-symmetric matrix random perturbation tests on a 3x3x3 momentum-harmonic cube.
coords=[(p,q,s) for p in (-1,0,1) for q in (-1,0,1) for s in (-1,0,1)]
nsq=np.array([sum(t*t for t in coord) for coord in coords])
g=np.exp(-nsq/2)
D0=np.diag(1-u*g+.7*(nsq==0))
Ghalf=np.diag(np.sqrt(g))
Pzero=np.diag((nsq==0).astype(float))
Korig=u*Ghalf@np.linalg.inv(D0)@Ghalf-mu*Pzero
k0eig=np.linalg.eigvalsh(Korig)
assert abs((k0eig[-6]-k0eig[-7])-Delta)<1e-12
rng=np.random.default_rng(20261011)
tested=0; max_eig_error=0.; min_observed_gap=100.; max_distance=0.
for epsilon in (.001,.004,.007,.010,.0104):
    assert epsilon<eps_crit
    L=u*epsilon/(dmin*(dmin-epsilon))
    assert 2*L<Delta
    for j in range(80):
        R=rng.normal(size=(27,27));V=R+R.T
        V*=epsilon/np.max(np.abs(np.linalg.eigvalsh(V)))
        Dp=D0+V
        assert np.min(np.linalg.eigvalsh(Dp))>0
        Kp=u*Ghalf@np.linalg.inv(Dp)@Ghalf-mu*Pzero
        pert=Kp-Korig
        opnorm=float(np.max(np.abs(np.linalg.eigvalsh(pert))))
        max_eig_error=max(max_eig_error,opnorm)
        assert opnorm<=L+1e-11
        evals=np.linalg.eigvalsh(Kp)
        gc=float(evals[-6]-evals[-7])
        min_observed_gap=min(min_observed_gap,gc)
        assert gc>=Delta-2*L-1e-10
        tested+=1

# Cross-sector Loewner and frequency inverse full block directly.
Nvec=len(nsq)
for xval in (0.05,.1,.4,1.,5.,25.):
    Ddyn=np.diag(1-u*g+xval+(nsq==0)*(k-k*k/(c+m*xval)))
    Kdyn=u*Ghalf@np.linalg.inv(Ddyn)@Ghalf-mu*Pzero
    min_psd=np.min(np.linalg.eigvalsh(Korig-Kdyn))
    assert min_psd>=-1e-12
    assert abs(Kdyn[np.where(nsq==1)[0][0],np.where(nsq==1)[0][0]]-k1(xval))<1e-12

series=[]
for j in range(0,9):
    nuf=j*nu1; xf=nuf*nuf
    series.append({'bosonic_transfer_index':j,'dimensionless_frequency':nuf,
                   'kappa_first_even':k1(xf),'kappa_uniform':k0(xf),
                   'dominant':'first-even' if k1(xf)>=k0(xf) else 'uniform'})
with (RES/'r04_matsubara_modes.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(series[0]));w.writeheader();w.writerows(series)

# Four-tool longitudinal holonomy factor <= 1, so no restoration of lost kernel norm.
rho=.2
fluxes=[]
for phi in (0.,.05,.25,.5,.75,1.):
    dc=lambda shift: min(abs(phi-(v+shift)) for v in range(-3,4))
    wplus=math.exp(-.5*rho*rho*dc(0.)**2)
    wminus=math.exp(-.5*rho*rho*dc(.5)**2)
    fluxes.append({'flux_Phi_over_Phi0':phi,'periodic_weight':wplus,
                   'antiperiodic_weight':wminus,'sector_spectral_weight':max(wplus,wminus)})
with (RES/'r04_four_tool_flux.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(fluxes[0]));w.writeheader();w.writerows(fluxes)

# Plot exact spectral inversion + optional 2-freq spectrum.
fig,ax=plt.subplots(figsize=(8.4,4.7));xs=np.linspace(0,3.8,1300)
ax.plot(np.sqrt(xs),[k1(q) for q in xs],label='First nonconstant Gaussian harmonic')
ax.plot(np.sqrt(xs),[k0(q) for q in xs],label='Uniform harmonic (Coulomb-reduced)')
ax.axvspan(math.sqrt(ra),math.sqrt(rb),color='grey',alpha=.15,label='Uniform wins (dynamic inversion)')
ax.axvline(nu1,color='black',ls='--',lw=1,label='300 K, first nonzero bosonic transfer')
ax.set(xlabel=r'Dimensionless bosonic frequency $\nu/\Omega_b$',ylabel='Static-normalized attractive eigenvalue',title='R04: dynamical channel inversion in the R03 toy model')
ax.grid(alpha=.22);ax.legend(loc='upper right',fontsize=8)
fig.tight_layout();fig.savefig(FIG/'r04_dynamic_inversion.pdf');fig.savefig(FIG/'r04_dynamic_inversion.png',dpi=175);plt.close(fig)

fig,ax=plt.subplots(figsize=(7.8,4.6))
labels=['First-even','Uniform']
xxbar=np.arange(2)
static=np.array([2*k1(0),2*k0(0)])
dyn=np.array([lam_two1,lam_two0])
ax.bar(xxbar-.18,static,.34,label='Static-only 2-frequency kernel')
ax.bar(xxbar+.18,dyn,.34,label='Retarded 2-frequency kernel')
ax.set_xticks(xxbar,labels)
ax.set(ylabel='Largest eigenvalue of 2x2 frequency matrix (unnormalized)',title='R04: dynamic inversion does not imply full 2-frequency reversal')
ax.grid(axis='y',alpha=.17);ax.legend(fontsize=9)
fig.tight_layout();fig.savefig(FIG/'r04_two_frequency_comparison.pdf');fig.savefig(FIG/'r04_two_frequency_comparison.png',dpi=175);plt.close(fig)

fig,ax=plt.subplots(figsize=(8.0,4.4))
esteps=np.linspace(0,eps_crit*.999,450)
Lsteps=u*esteps/(dmin*(dmin-esteps))
ax.plot(esteps,Delta-2*Lsteps,label='Guaranteed surviving six-mode spectral gap')
ax.axhline(0,color='black',lw=.8)
ax.axvline(eps_crit,ls='--',color='grey',label=r'$\varepsilon_{\rm suff}$')
ax.set(xlabel=r'Worst-case Hermitian optical perturbation norm $\varepsilon$',ylabel='Certified gap lower bound',title='R04: arbitrary anisotropy robustness certificate')
ax.grid(alpha=.22);ax.legend(fontsize=9)
fig.tight_layout();fig.savefig(FIG/'r04_anisotropy_bound.pdf');fig.savefig(FIG/'r04_anisotropy_bound.png',dpi=175);plt.close(fig)

Tcross=lambda x: math.sqrt(x)*ob/(2*math.pi*kbmev)
values={
 'RfourNuFirst':nu1,'RfourXFirst':x1T,
 'RfourStaticFirst':k1(0),'RfourStaticUniform':k0(0),
 'RfourDynamicFirst':k1(x1T),'RfourDynamicUniform':k0(x1T),
 'RfourDynamicFlipGap':k0(x1T)-k1(x1T),
 'RfourCrossLow':math.sqrt(ra),'RfourCrossHigh':math.sqrt(rb),
 'RfourCrossTempLow':Tcross(ra),'RfourCrossTempHigh':Tcross(rb),
 'RfourXCrossLow':ra,'RfourXCrossHigh':rb,
 'RfourTwoFirst':lam_two1,'RfourTwoUniform':lam_two0,
 'RfourTwoGap':lam_two1-lam_two0,
 'RfourDynSuppressionPercent':100*(1-max(k0(x1T),k1(x1T))/k1(0)),
 'RfourGapStatic':Delta,'RfourOpticalFloor':dmin,'RfourPerturbCritical':eps_crit,
 'RfourRobustSamples':tested,'RfourRandomGapMin':min_observed_gap,
 'RfourPerturbObservedMax':max_eig_error,
 'RfourCubicZero':coeff[0],'RfourCubicOne':coeff[1],
 'RfourCubicTwo':coeff[2],'RfourCubicThree':coeff[3]
}
with (ROOT/'src'/'r04_numbers.tex').open('w') as f:
    for name,value in values.items():
        f.write('\\newcommand{\\%s}{%.9g}\n'%(name,value))

result={
 'status':'Proved only for the cumulative R01-R04 specified toy model; not an ambient 300 K material',
 'inputs':{'lambda_R03_optimum':lam,'u':u,'k':k,'K':K,'mu_C':mu,'Omega_b_meV':ob,
           'temperature_K':T,'bosonic_transfer_nu':nu1,'rho':rho},
 'mode_results':{'static':{'first':k1(0),'uniform':k0(0)},
                'first_nonzero_bosonic_transfer':{'first':k1(x1T),'uniform':k0(x1T)},
                'frequency_crossover_x':{'lower':ra,'upper':rb},
                'frequency_crossover_nu':{'lower':math.sqrt(ra),'upper':math.sqrt(rb)},
                'crossover_T_first_bosonic_transfer_K':{'lower':Tcross(ra),'upper':Tcross(rb)}},
 'two_frequency_test':{'lambda_max_first':lam_two1,'lambda_max_uniform':lam_two0,
                       'first_even_still_dominant':bool(lam_two1>lam_two0)},
 'robustness':{'static_mode_gap':Delta,'optical_floor':dmin,
               'generic_Hermitian_perturbation_sufficient_radius':eps_crit,
               'matrix_random_tests_passed':tested,'observed_min_6mode_separation':min_observed_gap},
 'cubic_coefficients_ascending':coeff,
 'checks':{'independent_high_precision_crossover_error':max(abs(float(xra)-ra),abs(float(xrb)-rb)),
           'finite_matrix_static_and_dynamic_tested':True,
           'known_limitations':['Toy model harmonic Schur response, not a physically derived alpha2F',
                                'Frequency-independent Coulomb P0 term assumed, actual mu*(omega) unknown',
                                'Two-Matsubara test is not full Eliashberg with Z_n or anisotropic bands',
                                'Twisted ring holonomy is engineered only and has no shown intrinsic pairing gain',
                                'No identified 0.1 MPa material with Meissner screening or real Tc of 300 K']}
}
(RES/'r04_computed_results.json').write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
(RES/'r04_validation.txt').write_text(
    f'Model R04: exact Matsubara two-field Schur response, two crossover roots, static robust spectral projector.\n'
    f'300 K bosonic nu/Omega_b={nu1:.12f}. First harmonic {k1(x1T):.12f}; uniform {k0(x1T):.12f}.\n'
    f'Cubic coefficients increasing order: {coeff}. Real roots: {reals}.\n'
    f'Two-frequency largest eigenvalues: first-even={lam_two1:.12f}, uniform={lam_two0:.12f}.\n'
    f'Arbitrary selfadjoint optical perturbation sufficient bound={eps_crit:.12f}.\n'
    f'Executed {tested} deterministic random symmetric perturbation checks; all passed.\n'
    f'High precision independent crossover check: abs gap={result["checks"]["independent_high_precision_crossover_error"]:.3g}.\n'
    f'All experimental and microscopic claims remain open, not asserted.\n')
print(json.dumps({'mode':result['mode_results'],'two_frequency':result['two_frequency_test'],
                  'eps_crit':eps_crit,'tested':tested},indent=2))
