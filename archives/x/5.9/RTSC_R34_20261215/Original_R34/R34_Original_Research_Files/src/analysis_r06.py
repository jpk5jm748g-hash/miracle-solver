#!/usr/bin/env python3
"""R06: infinite-frequency nonlinear existence theorem (proved in TeX),
finite-N self-consistent isotropic Eliashberg solutions, clean London diagnostic,
T^3 multi-band state counting and restricted optical-sum bound, and ring flux.
All calculations remain hypothetical. Not an atomistic Tc prediction.
"""
from pathlib import Path
import json, csv, math
import numpy as np
from scipy.constants import hbar, m_e, k as k_B, e, mu_0
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'results'; FIG=ROOT/'figures'; SRC=ROOT/'src'
for p in (RES,FIG):p.mkdir(exist_ok=True,parents=True)
REF=json.loads((RES/'r05_results.json').read_text())
S=REF['spectrum']['S_legal_scaffold']
SP=S['normal']; b=math.exp(-.25**2/2)
LAM0=sum(l for l,E in SP)
LAM1=b*LAM0
kB_meV=k_B/e*1000
SIGMA=.25
A=.4e-9
NE=6e28
T0=300.
CUTOFF=800.
HMIN=math.exp(-.2**2/32)
TXY_COEFF=2.2017


def matrices(T,N):
    n=np.arange(N,dtype=np.int64)
    w=(2*n+1)*math.pi*kB_meV*T
    ell=np.arange(2*N,dtype=np.float64)
    nu=2*math.pi*kB_meV*T*ell
    L=np.zeros_like(nu)
    for l,E in SP: L+=l*E**2/(E**2+nu**2)
    ii=np.abs(n[:,None]-n[None,:])
    jj=n[:,None]+n[None,:]+1
    plus=L[ii]+L[jj]
    minus=L[ii]-L[jj]
    chi=1/(1+(w/CUTOFF)**4)
    pair_uniform=plus-.24*np.outer(chi,chi)
    Znormal=1+(L[0]+2*np.r_[0.,np.cumsum(L[1:N])])/(2*n+1)
    return w,plus,minus,pair_uniform,Znormal


def nonlinear_swave(T,N,seed=None,threshold=7e-12,max_iter=12000):
    w,plus,minus,pair,Znormal=matrices(T,N)
    piT=math.pi*kB_meV*T
    if seed is None:
        D=100/(1+(np.arange(N)/5.)**1.8)
    else:
        D=np.interp(np.arange(N),np.linspace(0,N-1,len(seed)),seed)
    Z=Znormal.copy(); convergence=False
    for count in range(max_iter):
        absn=np.hypot(w,D)
        normpart=w/absn
        znew=Znormal+minus@(normpart-1.)/(2*np.arange(N)+1)
        dnew=piT*(pair@(D/absn))/znew
        rDelta=float(np.max(np.abs(dnew-D)))
        rZ=float(np.max(np.abs(znew-Z)))
        delta=.28
        D=(1-delta)*D+delta*dnew
        Z=(1-delta)*Z+delta*znew
        if rDelta<threshold and rZ<threshold:
            convergence=True
            break
    absn=np.hypot(w,D)
    zactual=Znormal+minus@(w/absn-1.)/(2*np.arange(N)+1)
    dactual=piT*(pair@(D/absn))/zactual
    maxD=float(np.max(np.abs(D-dactual)))
    maxZ=float(np.max(np.abs(Z-zactual)))
    Q=2*piT*float(np.sum(D**2/(zactual*absn**3)))
    ans=dict(N=N,T_K=T,Delta0_meV=float(D[0]),Delta1_meV=float(D[1]),
        Delta_last_meV=float(D[-1]),Z0=float(zactual[0]),Znormal0=float(Znormal[0]),
        Q_clean_local=Q,iterations=count+1,converged=convergence,
        maximum_gap_residual_meV=maxD,maximum_Z_residual=maxZ)
    return ans,D,zactual


def nonlinear_frozen_first(T,N,h=1.):
    w,plus,minus,pair,Znormal=matrices(T,N)
    W=b*h*plus
    D=90/(1+(np.arange(N)/5.)**2)
    piT=math.pi*kB_meV*T
    for it in range(7000):
        dn=piT*(W@(D/np.hypot(w,D)))/Znormal
        residual=float(np.max(np.abs(dn-D)))
        D=.75*D+.25*dn
        if residual<6e-11:break
    dn=piT*(W@(D/np.hypot(w,D)))/Znormal
    return dict(N=N,T_K=T,holonomy=h,Delta0_meV=float(D[0]),
                Q_harmonic_proxy=float(2*piT*np.sum(D**2/(Znormal*np.hypot(w,D)**3))),
                max_residual_meV=float(np.max(np.abs(D-dn))),iters=it+1)


# Nonlinear self-consistent and first even harmonic proxy, Matsubara convergence.
convergence=[]
for N in (48,96,192,384,768):
    ans,D,Z=nonlinear_swave(T0,N)
    assert ans['converged'] and ans['maximum_gap_residual_meV']<3e-10
    convergence.append({'channel':'uniform_selfconsistent',**ans})
    for h in (1,HMIN):
        zz=nonlinear_frozen_first(T0,N,h)
        assert zz['max_residual_meV']<3e-10
        convergence.append({'channel':'first_harmonic_frozen_Z',**zz})
assert abs([p for p in convergence if p['channel']=='uniform_selfconsistent' and p['N']==768][0]['Delta0_meV']-convergence[0]['Delta0_meV'])<.001
with (RES/'r06_gap_convergence.csv').open('w',newline='') as f:
    cols=sorted({k for r in convergence for k in r})
    w=csv.DictWriter(f,cols);w.writeheader();w.writerows(convergence)

selfT=[]
for T in (150,200,250,275,300,310,325,350,375,400,425,440):
    ans,D,Z=nonlinear_swave(T,256)
    assert ans['maximum_gap_residual_meV']<3e-9
    selfT.append(ans)
with (RES/'r06_T_sweep.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,list(selfT[0]));w.writeheader();w.writerows(selfT)

# N=768 final high-convergence self-consistent solution at 300 K
uniform300=[p for p in convergence if p['channel']=='uniform_selfconsistent' and p['N']==768][0]
first300=[p for p in convergence if p['channel']=='first_harmonic_frozen_Z' and p['N']==768 and p['holonomy']==1][0]
first_worst=[p for p in convergence if p['channel']=='first_harmonic_frozen_Z' and p['N']==768 and p['holonomy']<1][0]
Q=uniform300['Q_clean_local']

# First-mode analytic gap exact only in the N=1 frozen normal-state Z problem.
w0=math.pi*kB_meV*T0
L11=sum(l*E**2/(E**2+(2*math.pi*kB_meV*T0)**2) for l,E in S['first'])
B00=(LAM1+L11)/(1+LAM0)
finite_one_mode_Delta=w0*math.sqrt(B00**2-1)
assert B00>1

# Bloch-state capacity and optical-weight bound on a cubic T^3.
occupancy_cell=NE*A**3
assert occupancy_cell>2.0
holes_two=(4-occupancy_cell)/A**3
assert holes_two>0
T_HOP=hbar*hbar/(2*m_e*A*A)/e
weighted_lambdaomega_eV=sum(l*E for l,E in SP)/1000

def band_at_t(B,t,T,grid=150):
    # deterministic Brillouin-zone midpoint integration; disjoint copies of simple cubic band.
    qq=(np.arange(grid)+.5)*(2*math.pi/grid)-math.pi
    cos=np.cos(qq)
    s=(cos[:,None,None]+cos[None,:,None]+cos[None,None,:])
    eps=-2*t*s
    ft=NE*A**3/(2*B)
    assert 0<ft<1
    kb_eV=k_B*T/e
    def occ(mu):
        return 1/(1+np.exp(np.clip((eps-mu)/kb_eV,-80,80)))
    mu=brentq(lambda m:float(occ(m).mean())-ft,-6.1*t,6.1*t,xtol=2e-14)
    f=occ(mu)
    cosmean=float(np.mean(f*cos[:,None,None]))
    ndia=float(2*B*cosmean/A**3)
    Efermi=mu+6*t
    m_edge_ratio=T_HOP/t
    eta=weighted_lambdaomega_eV/Efermi
    n_stiff_equiv=ndia*Q/m_edge_ratio # same scale expressed using m_e
    lamLondon=math.sqrt(m_e/(mu_0*e*e*n_stiff_equiv))
    Tphase=TXY_COEFF*hbar*hbar*A*n_stiff_equiv/(4*m_e*k_B)
    return dict(B=B,t_eV=t,grid=grid,T_K=T,fill_per_band=ft,
         mu_eV=mu,EF_from_band_bottom_eV=Efermi, m_edge_over_m_e=m_edge_ratio,
         lambdaOmega_over_EF=eta,diamagnetic_effective_density_m3=ndia,
         Q=Q,effective_London_density_per_m_e_m3=n_stiff_equiv,
         lambda_L_nm=lamLondon*1e9,XY_proxy_K=Tphase)

bands=[]
for B in (2,3,4):
    for t in (T_HOP,.80):
        for ng in (96,160,192):
            bands.append(band_at_t(B,t,T0,grid=ng))
with (RES/'r06_tightbinding_grid.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,list(bands[0]));w.writeheader();w.writerows(bands)

# Derive 300-K fixed-density minimum hopping required by eta <= 0.10.
# Grid 160 evaluation repeated for determinism and reproducibility.
tcrit=brentq(lambda t:band_at_t(3,t,300,160)['lambdaOmega_over_EF']-.1,.45,1.3,xtol=5e-10)
three=band_at_t(3,.80,300,192)
two=band_at_t(2,T_HOP,300,192)
three_mass1=band_at_t(3,T_HOP,300,192)
# No double counting: Q already contains 1/Z. factorized clean local approximation only.
need_n_london=4*m_e*k_B*T0/(TXY_COEFF*hbar*hbar*A)
assert three['XY_proxy_K']>300 and two['XY_proxy_K']<300
assert three['lambdaOmega_over_EF']<.1
assert holes_two*Q<need_n_london

# Ring/fluxoid London functional: E_n,delta = C (n+delta -phi)^2,
# delta=0 ordinary bundle or delta=1/2 engineered π junction; neither is automatic
# from nonorientability of the substrate. Radius R and conducting area Ac.
R=1e-6;Ac=(150e-9)**2
n_stiff_effective=three['effective_London_density_per_m_e_m3']
Cjoule=math.pi*Ac*n_stiff_effective*hbar*hbar/(4*m_e*R)
flux=np.linspace(0,1,401)
Ering=[]
for x in flux:
    d0=min(abs(x-j) for j in range(-2,4))
    d1=min(abs(x-j-.5) for j in range(-2,4))
    Ering.append({'flux_over_phi0':float(x), 'periodic_meV':1000*Cjoule/e*d0*d0,
                  'pi_twist_meV':1000*Cjoule/e*d1*d1,
                  'selected_meV':1000*Cjoule/e*min(d0,d1)**2})
with (RES/'r06_fluxoid_energy.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,list(Ering[0]));w.writeheader();w.writerows(Ering)

# Full angular T^3 nonlinear gap with all odd cosine harmonics retained.
# The theorem for its entire infinite operator (normal-state Z fixed) is in TeX.
# The numerical convolution is done by the EXACT discrete heat Fourier symbol.
def full_angular_nonlinear(T,N,Nk):
    w,plus,minus,pair,Znormal=matrices(T,N)
    piT=math.pi*kB_meV*T
    x=2*math.pi*np.arange(Nk)/Nk
    ff=np.fft.rfftfreq(Nk,d=1/Nk)
    heat=np.exp(-SIGMA**2*ff**2/2)
    D=90*np.cos(x)[None,:]/(1+(np.arange(N)[:,None]/5)**2)
    for it in range(1800):
        src=D/np.hypot(w[:,None],D)
        smoothed=np.fft.irfft(np.fft.rfft(src,axis=1)*heat[None,:],n=Nk,axis=1)
        dn=piT*(plus@smoothed)/Znormal[:,None]
        r=float(np.max(np.abs(dn-D)))
        D=.75*D+.25*dn
        if r<2e-10:break
    src=D/np.hypot(w[:,None],D)
    smoothed=np.fft.irfft(np.fft.rfft(src,axis=1)*heat[None,:],n=Nk,axis=1)
    check=piT*(plus@smoothed)/Znormal[:,None]
    harm=np.fft.rfft(D[0])/Nk
    Qkernel=2*piT*np.sum(D**2/(Znormal[:,None]*np.hypot(w[:,None],D)**3),axis=0)
    # Direction-dependent clean-local proxy: normal lattice-current sin(k_x) weight.
    vx=np.sin(x)**2
    return dict(N=N,Nk=Nk,T_K=T,Delta_max_meV=float(np.max(D[0])),
        first_cos_meV=float(2*harm[1].real),third_cos_meV=float(2*harm[3].real),
        fifth_cos_meV=float(2*harm[5].real),seventh_cos_meV=float(2*harm[7].real),
        Q_average=float(Qkernel.mean()),Q_x_sin2_weight=float(np.mean(Qkernel*vx)/np.mean(vx)),
        max_gap_residual_meV=float(np.max(np.abs(D-check))),
        source_uniform_leakage=float(np.max(np.abs(np.mean(src,axis=1)))),iterations=it+1),D,x

angular_rows=[]
for nn in (48,96,192,384,768):
    for nk in (64,128,256) if nn<=384 else (256,):
        ar,_,_=full_angular_nonlinear(T0,nn,nk)
        assert ar['max_gap_residual_meV']<4e-10
        assert ar['source_uniform_leakage']<1e-12
        angular_rows.append(ar)
with (RES/'r06_angular_gap_convergence.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,list(angular_rows[0]));w.writeheader();w.writerows(angular_rows)
full_aniso,AnisoGap,AnisoX=full_angular_nonlinear(300,768,256)
Qan=full_aniso['Q_average']
Qx=full_aniso['Q_x_sin2_weight']
# These anisotropic response figures still factor the R05 uniform momentum measure
# from the TB optical weight: deliberately NOT an atomistic Kubo calculation.
for name,qq in [('transverse',Qan),('longitudinal_sin2_weight',Qx)]:
    nopt=three['diamagnetic_effective_density_m3']*qq/three['m_edge_over_m_e']
    full_aniso[name+'_london_nm']=math.sqrt(m_e/(mu_0*e*e*nopt))*1e9
    full_aniso[name+'_XY_proxy_K']=TXY_COEFF*hbar*hbar*A*nopt/(4*m_e*k_B)
assert full_aniso['longitudinal_sin2_weight_XY_proxy_K']>300

fig,ax=plt.subplots(figsize=(7.2,4.25))
ax.plot(AnisoX,AnisoGap[0,:],label=r'nonlinear $\Delta_0(k_x)$')
ax.plot(AnisoX,full_aniso['first_cos_meV']*np.cos(AnisoX),ls='--',label=r'first cosine harmonic only')
ax.set_xlabel(r'Momentum coordinate $k_x$ on $\mathbb{T}^3$')
ax.set_ylabel(r'Gap $\Delta_0$ (meV)')
ax.set_title('R06: all odd momentum harmonics generated and retained')
ax.legend();ax.grid(alpha=.25);fig.tight_layout()
fig.savefig(FIG/'r06_full_angular_gap.pdf');fig.savefig(FIG/'r06_full_angular_gap.png',dpi=170);plt.close(fig)

# Figures
plt.figure(figsize=(7.2,4.1))
plt.plot([r['N'] for r in convergence if r['channel']=='uniform_selfconsistent'],
         [r['Delta0_meV'] for r in convergence if r['channel']=='uniform_selfconsistent'],'o-',label=r'fully coupled isotropic $\Delta_0$')
plt.plot([r['N'] for r in convergence if r['channel']=='first_harmonic_frozen_Z' and r['holonomy']==1],
         [r['Delta0_meV'] for r in convergence if r['channel']=='first_harmonic_frozen_Z' and r['holonomy']==1],'s-',label=r'first harmonic, frozen $Z_n$')
plt.xlabel('Positive Matsubara cutoff N');plt.ylabel(r'$\Delta_0(300\,\mathrm{K})$ (meV)')
plt.title('R06: convergent nonlinear Matsubara solutions')
plt.grid(alpha=.25);plt.legend();plt.tight_layout()
plt.savefig(FIG/'r06_nonlinear_gap_convergence.pdf');plt.savefig(FIG/'r06_nonlinear_gap_convergence.png',dpi=170);plt.close()

fig,ax=plt.subplots(figsize=(7.2,4.1))
ax.plot([r['T_K'] for r in selfT],[r['Delta0_meV'] for r in selfT],'o-',label=r'$\Delta_0(T)$ (meV)')
ax.set_xlabel('Temperature (K)');ax.set_ylabel(r'$\Delta_0$ (meV)');ax.grid(alpha=.25)
ax2=ax.twinx()
ax2.plot([r['T_K'] for r in selfT],[r['Q_clean_local'] for r in selfT],'s--',label='Clean local London Q')
ax2.set_ylabel('Dimensionless Q')
ax.set_title('R06: coupled nonlinear Eliashberg and response proxy')
ha,la=ax.get_legend_handles_labels();hb,lb=ax2.get_legend_handles_labels();ax.legend(ha+hb,la+lb,loc='upper right')
fig.tight_layout();fig.savefig(FIG/'r06_T_dependence.pdf');fig.savefig(FIG/'r06_T_dependence.png',dpi=170);plt.close(fig)

fig,ax=plt.subplots(figsize=(7.2,4.1))
for t in (T_HOP,.8):
    rows=[next(p for p in bands if p['B']==B and abs(p['t_eV']-t)<1e-10 and p['grid']==192) for B in (2,3,4)]
    ax.plot([r['B'] for r in rows],[r['XY_proxy_K'] for r in rows],'o-',label=f't = {t:.3f} eV')
ax.axhline(300,color='black',ls='--',lw=.9,label='300 K target')
ax.set_xticks([2,3,4]);ax.set_xlabel('Number of spin-degenerate cubic bands')
ax.set_ylabel('Factorized XY stiffness screen (K)')
ax.set_title('R06: lattice state count changes the phase margin')
ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(FIG/'r06_bandcount_phase.pdf');fig.savefig(FIG/'r06_bandcount_phase.png',dpi=170);plt.close(fig)

fig,ax=plt.subplots(figsize=(7.2,4.1))
ax.plot([r['flux_over_phi0'] for r in Ering],[r['periodic_meV'] for r in Ering],label='periodic condensate')
ax.plot([r['flux_over_phi0'] for r in Ering],[r['pi_twist_meV'] for r in Ering],label='engineered pi-twisted condensate')
ax.plot([r['flux_over_phi0'] for r in Ering],[r['selected_meV'] for r in Ering],lw=2,label='lower fluxoid envelope')
ax.set_ylabel('London ring kinetic energy (meV)')
ax.set_xlabel(r'External flux $\Phi/\Phi_0$')
ax.set_title('R06: Möbius-compatible sector exchange is NOT spontaneous')
ax.legend();ax.grid(alpha=.25);fig.tight_layout();fig.savefig(FIG/'r06_ring_fluxoid.pdf');fig.savefig(FIG/'r06_ring_fluxoid.png',dpi=170);plt.close(fig)

RESULT={
  'scope':'R06 exact infinite Matsubara nonlinear solution for fixed normal Z first harmonic (analytic proof in paper), finite-N fully coupled isotropic Eliashberg, clean-local London diagnostic, cubic tight-binding electron state count, optical sum bound, ring fluxoid energy. No actual room-temperature superconducting material is identified.',
  'parameters':{'T_K':300,'sigma':SIGMA,'normal_lambda':LAM0,'first_lambda':LAM1,'spectrum_normal':SP,'n_e_per_m3':NE,'a_m':A,'mu_star_uniform':.12,'mu_star_first':0,'London_factorization_model':'clean local no vertex correction'},
  'infinite_frequency_nonlinear_existence':{'B00_at_300K':B00,'B00_strictly_greater_1':True,'one_mode_exact_Delta0_meV':finite_one_mode_Delta,'unbounded_N_proof':'variational compact positive kernel coercivity theorem in src/r06_extension.tex','full_selfconsistent_Z_proven_in_infinite_volume':False},
  'coupled_uniform_300K_768':uniform300,
  'full_angular_nonlin_frozen_normal_Z_300K':full_aniso,
  'frozen_first_300K_768':first300,
  'frozen_first_worst_flux_300K_768':first_worst,
  'band_count':{'electrons_per_a3_cell':occupancy_cell,'minimum_spin_degenerate_bands':math.ceil(occupancy_cell/2),'two_band_hole_density_per_m3':holes_two,'two_band_optical_diamagnetic_max_with_edge_mass_me':holes_two,
                'required_effective_diamagnetic_density_for_XY300_per_m_e_m3':need_n_london,'minimal_t_eV_for_eta_le_0p1_threebands_grid160':tcrit,'m_edge_at_tcrit_over_me':T_HOP/tcrit,
                'reference_3band_t0p8_grid192':three,'reference_2band_m_edge_me_grid192':two,'reference_3band_m_edge_me_grid192':three_mass1,
                'weighted_lambda_omega_eV':weighted_lambdaomega_eV},
  'ring':{'R_m':R,'area_m2':Ac,'kinetic_prefactor_meV':1000*Cjoule/e,'max_lower_envelope_meV':1000*Cjoule/e/16,
          'flux_quantum_weber':6.62607015e-34/(2*e),'pi_sector_requires_added_junction_or_holonomy':True},
  'numerical_checks':{'uniform_N48_N768_Delta0_abs_diff_meV':abs(uniform300['Delta0_meV']-convergence[0]['Delta0_meV']),
       'flux_h_min':HMIN,'TB_grid_sizes':[96,160,192], 'numerical_certification':'residuals and cutoff/grid convergence, not interval arithmetic'}
}
(RES/'r06_results.json').write_text(json.dumps(RESULT,indent=2,ensure_ascii=False)+'\n')

def deff(name,val):
    return f'\\newcommand{{\\{name}}}{{{val}}}\n'
ns=''
for name,val in [
 ('RsixBZero',f'{B00:.9f}'),('RsixOneModeGap',f'{finite_one_mode_Delta:.6f}'),
 ('RsixUniformGap',f'{uniform300["Delta0_meV"]:.6f}'),('RsixUniformZ',f'{uniform300["Z0"]:.6f}'),
 ('RsixQ',f'{Q:.9f}'),
 ('RsixAnisoMax',f'{full_aniso["Delta_max_meV"]:.6f}'),
 ('RsixAnisoThird',f'{full_aniso["third_cos_meV"]:.6f}'),
 ('RsixAnisoQ',f'{full_aniso["Q_average"]:.9f}'),
 ('RsixAnisoQx',f'{full_aniso["Q_x_sin2_weight"]:.9f}'),
 ('RsixAnisoLondon',f'{full_aniso["longitudinal_sin2_weight_london_nm"]:.6f}'),
 ('RsixAnisoXY',f'{full_aniso["longitudinal_sin2_weight_XY_proxy_K"]:.6f}'),('RsixFirstGap',f'{first300["Delta0_meV"]:.6f}'),('RsixFirstWorstGap',f'{first_worst["Delta0_meV"]:.6f}'),
 ('RsixNSites',f'{occupancy_cell:.6f}'),('RsixTwoHoleDensity',f'{holes_two/1e27:.6f}'),
 ('RsixThreeGapF',f'{three["EF_from_band_bottom_eV"]:.6f}'),('RsixThreeDrude',f'{three["diamagnetic_effective_density_m3"]/1e28:.6f}'),
 ('RsixThreeLondon',f'{three["lambda_L_nm"]:.6f}'),('RsixThreeXY',f'{three["XY_proxy_K"]:.6f}'),
 ('RsixThreeMigdal',f'{three["lambdaOmega_over_EF"]:.6f}'),
 ('RsixTHop',f'{tcrit:.6f}'),('RsixEdgeMass',f'{three["m_edge_over_m_e"]:.6f}'),
 ('RsixNeedStiff',f'{need_n_london/1e27:.6f}'),('RsixRingC',f'{1000*Cjoule/e:.6f}')]:ns+=deff(name,val)
(SRC/'r06_numbers.tex').write_text(ns)
print(json.dumps({'uniform300':uniform300,'first300':first300,'full_angular_300K':full_aniso,'3band t0p8':three,'2band t0':two,'tcrit':tcrit,'ring_C_meV':1000*Cjoule/e},indent=2))
