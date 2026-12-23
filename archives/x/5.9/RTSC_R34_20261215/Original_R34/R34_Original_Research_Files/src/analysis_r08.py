#!/usr/bin/env python3
"""R08: anisotropic periodic Gaussian, one-pole retarded coupling,
exact 300 K Rayleigh witness and dynamic Lindhard positivity.
Model-only results; not a material prediction.
"""
from pathlib import Path
import csv,json,math
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq,minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE=Path(__file__).resolve().parent.parent
RES,FIG,SRC=[BASE/x for x in ('results','figures','src')]
for p in (RES,FIG):p.mkdir(exist_ok=True)
T=300.;KB=8.617333262145e-5;KT=KB*T;NU=2*math.pi*KT
B=3;hop=.8;occ=3.84;HMIN=math.exp(-.2**2/32)
S0=.4;SP=4.;PH=.112;LAMBDA=5.2
ref=json.loads((RES/'r07_results.json').read_text())
E_REF=np.array(ref['input']['phonon_energy_meV'])/1000
G_REF=np.array(ref['input']['gamma_R05'])


def theta(s):
    # positive theta-series; terms beyond bound exp(-s^2/2 M^2)
    M=int(math.ceil(max(20,12/s)))
    return 1+2*sum(math.exp(-.5*(s*m)**2) for m in range(1,M+1))

def heat0(sx,sp):return theta(sx)*theta(sp)**2

def coupling(sx,sp,E,lam):
    b=math.exp(-.5*sx*sx)
    r=E*E/(E*E+NU*NU)
    witness=b*lam*(1+r)/(1+lam)
    H=heat0(sx,sp)
    bare_q0=E*math.sqrt(1+2*H*lam)
    return {'b':b,'r':r,'W':witness,'W_worst_flux':witness*HMIN,
            'H0':H,'bare_forward_eV':bare_q0,'lambda_first_harmonic':b*lam}

baseline=coupling(S0,SP,PH,LAMBDA)
tuned=coupling(S0,2.6,PH,LAMBDA)
ref_gg=G_REF*np.exp((S0**2-.25**2)/2)
v=E_REF*np.sqrt(ref_gg)
Ktwo=np.diag(E_REF**2)+2*heat0(S0,SP)*np.outer(v,v)
S_fixed_bare=math.sqrt(float(np.linalg.eigvalsh(Ktwo)[-1]))
S_fixed_witness=math.exp(-.5*S0*S0)*sum(g*(1+e**2/(e**2+NU**2)) for g,e in zip(ref_gg,E_REF))/(1+sum(ref_gg))

# At specified bx=e^-sx^2/2, h=theta_x theta_perp^2, and requested
# first-block certificate W>=target, lambda_min=target/(b(1+r)-target).
# Writing x=(E/NU)^2 yields convex F(x)=E_bare^2/NU^2 on
# x > (target-b)/(2*b-target), provided b<target<2*b.
def optimal_pole(sx,sp,target):
    b=math.exp(-.5*sx*sx);h=heat0(sx,sp)
    a=b-target;c=2*b-target
    if a>=0 or c<=0:raise ValueError('Require b<target<2b')
    L=2*h*target
    # F'(x) polynomial: (c^2+L*c)x^2 +2*a*(c+L)x+(a^2+L*a)=0.
    A=c*c+L*c;Bcoef=2*a*(c+L);C=a*a+L*a
    d=Bcoef*Bcoef-4*A*C
    x=(-Bcoef+math.sqrt(d))/(2*A)
    assert x > -a/c
    e=NU*math.sqrt(x);r=x/(1+x)
    lam=target/(b*(1+r)-target)
    q=coupling(sx,sp,e,lam)
    assert abs(q['W']-target)<1e-10
    return {**q,'sx':sx,'sp':sp,'pole_eV':e,'lambda0':lam,'x':x,
            'd2F_positive':2*L*b*(target-b)/(a+c*x)**3}

wtarget=1.02/HMIN
res=minimize_scalar(lambda s:optimal_pole(float(s),SP,wtarget)['bare_forward_eV'],
                    bounds=(.18,.9),method='bounded',options={'xatol':1e-13})
pole_opt=optimal_pole(res.x,SP,wtarget)

# Gaussian Fourier coefficient exact identity and full 3D weighted Rayleigh.
def mesh_fermi(N):
    k=2*np.pi*np.arange(N,dtype=float)/N-np.pi
    eps=-2*hop*(np.cos(4*k)[:,None,None]+np.cos(k)[None,:,None]+np.cos(k)[None,None,:])
    mu=brentq(lambda m:float(expit((m-eps)/KT).mean()-occ/(2*B)),-5,5)
    f=expit((mu-eps)/KT)
    deriv=f*(1-f)/KT
    NF=B*deriv.mean()
    w=deriv/deriv.mean()
    return k,eps,mu,NF,w

def weighted_first_block(N,sx,sp,E,lam):
    k,eps,mu,NF,w=mesh_fermi(N)
    m=np.fft.fftfreq(N)*N
    G=np.exp(-.5*(sx*sx*m[:,None,None]**2+sp*sp*m[None,:,None]**2+sp*sp*m[None,None,:]**2))
    conv=lambda x:np.fft.ifftn(np.fft.fftn(x)*G).real
    C=conv(w)
    u=np.broadcast_to(np.cos(k)[:,None,None],w.shape)
    A=float(np.mean(w*u*conv(w*u)))
    S=float(np.mean(w*C))
    num=(lam*(1+E*E/(E*E+NU*NU)))*A
    den=float(np.mean(w*u*u*(1+lam*C)))
    quotient=num/den
    ana=coupling(sx,sp,E,lam)['W']
    assert abs(np.mean(w*u*u)-.5)<1e-10
    assert abs(float(np.mean(w*u*u*C))-.5*S)<1e-9
    assert S >= 1-1e-9
    assert A>=math.exp(-sx*sx/2)*S/2-1e-10
    assert quotient >= ana-1e-9
    return dict(N=N,mu_eV=mu,DNF_eV_inverse=NF,S=S,angular_numer=A,
                weighted_Rayleigh=quotient,exact_bound=ana,
                normalZ_min=float(np.min(1+lam*C)),normalZ_max=float(np.max(1+lam*C)),
                c_fourier_01=math.exp(-sx*sx/2),spectrum_anisotropic=True)

weights=[weighted_first_block(n,S0,SP,PH,LAMBDA) for n in (32,48,64,96)]

# Dynamic noninteracting Lindhard spectral weight: exact positivity on i nu
# is analytic. Grid evaluations are regression only; the code uses the
# continuous divided difference at degenerate band energies.
k,eps,mu,NF,w=mesh_fermi(64)
f=expit((mu-eps)/KT)

# q vectors are chosen as reciprocal-grid shifts to avoid interpolation.
def susceptibility(qidx,nu):
    dq=tuple(int(i) for i in qidx)
    ep=np.roll(eps,shift=dq,axis=(0,1,2))
    fp=np.roll(f,shift=dq,axis=(0,1,2))
    de=ep-eps
    df=f-fp
    if nu==0:
        mid=.5*(eps+ep)
        fm=expit((mu-mid)/KT)
        derivative=fm*(1-fm)/KT
        rat=np.divide(df,de,out=np.zeros_like(de),where=np.abs(de)>1e-8)
        rat=np.where(np.abs(de)<1e-8,derivative,rat)
    else:
        rat=df*de/(de*de+nu*nu)
    return float(2*B*np.mean(rat))

qtest=[]
for q in [(0,0,0),(1,0,0),(2,0,0),(4,0,0),(8,0,0),(0,4,0),(0,8,0),
          (0,16,16),(0,32,0),(0,32,32),(8,16,16),(16,16,16),
          (16,32,0),(16,32,32),(24,16,16),(32,32,32)]:
    chi0=susceptibility(q,0)
    chis=[susceptibility(q,om) for om in [NU/2,NU,2*NU,4*NU]]
    assert chi0>=-1e-10 and min(chis)>=-1e-10 and max(chis)<=chi0+1e-8
    qrad=[(2*math.pi*i/64) for i in q]
    # actual periodic theta values via positive-periodic Fourier (Poisson)
    # here a sufficiently converged direct integer Fourier sum
    ht=1.
    for ss,qq in zip((S0,SP,SP),qrad):
        aa=1+2*sum(math.exp(-.5*(ss*m)**2)*math.cos(m*qq) for m in range(1,150))
        ht*=aa
    bb=PH*math.sqrt(1+chi0/NF*LAMBDA*ht)
    qtest.append(dict(q_grid=q,chi_static=chi0,chi_dynamic=chis,
                      gaussian_H_q=ht,bare_eV=bb))
qmax_sample=max(qtest,key=lambda x:x['bare_eV'])

out={'scope':'Explicit anisotropic periodic Gaussian and reference noninteracting electron-ion quadratic model at 300 K; not a material prediction',
     'model_input':{'T_K':T,'electron_bands':3,'hopping_eV':hop,'electrons_per_cell':occ,'sigma_x':S0,'sigma_yz':SP,'Omega_eV':PH,'lambda0':LAMBDA,'holonomy_hmin':HMIN},
     'R07_reference':{'isotropic_sigma_half_eV':ref['theorem']['bare_max_eV_new'],
                       'isotropic_family_proved_lower_eV':ref['theorem']['rigorous_uniform_lower_bound_bare_max_eV']},
     'R08_fixedS':{'forward_bare_eV':S_fixed_bare,'witness':S_fixed_witness},
     'R08_explicit':baseline,
     'R08_tuned_transverse':tuned,
     'R08_optimized_1pole_with_worst_flux_min_1p02':pole_opt,
     'regression':{'fermi_weighted':weights,'q_grid_dynamic':qtest,
                   'sampled_peak_q':qmax_sample,
                   'dynamic_analytic':'0 <= chi_0(q,i nu) <= chi_0(q,0) for every continuum q and Matsubara nu by Fermi monotonicity and positive spectral terms'},
     'important_caveat':'The q=0+ bare frequency is not an a priori bound on every q; numeric q tests are not a continuum supremum certificate.'}
(RES/'r08_results.json').write_text(json.dumps(out,indent=2),encoding='utf8')
with (RES/'r08_weighted_rayleigh.csv').open('w',newline='') as fcsv:
    wr=csv.DictWriter(fcsv,fieldnames=list(weights[0].keys()));wr.writeheader();wr.writerows(weights)
with (RES/'r08_chi_dynamic.csv').open('w',newline='') as fcsv:
    wr=csv.writer(fcsv);wr.writerow(['qx_grid','qy_grid','qz_grid','chi0','chi_nu_half','chi_nu','chi_2nu','chi_4nu','H_q','bare_eV'])
    for d in qtest:wr.writerow([*d['q_grid'],d['chi_static'],*d['chi_dynamic'],d['gaussian_H_q'],d['bare_eV']])

sigma_grid=np.linspace(.23,.9,90)
scan=[]
for s in sigma_grid:
    gg=G_REF*np.exp((s*s-.25**2)/2)
    v=E_REF*np.sqrt(gg)
    fS=math.sqrt(float(np.linalg.eigvalsh(np.diag(E_REF**2)+2*heat0(s,SP)*np.outer(v,v))[-1]))
    wS=math.exp(-.5*s*s)*sum(g*(1+e*e/(e*e+NU*NU)) for g,e in zip(gg,E_REF))/(1+sum(gg))
    scan.append([s,fS,wS])
with (RES/'r08_fixedS_anisotropy.csv').open('w',newline='') as fcsv:
    wr=csv.writer(fcsv);wr.writerow(['sigma_x','forward_bare_eV','witness']);wr.writerows(scan)

fig,ax=plt.subplots(figsize=(8.3,4.8))
xx=np.asarray(scan)
ax.plot(xx[:,0],xx[:,1],label='R08: anisotropic S, $\\sigma_\\perp=4$',lw=2)
ax.axhline(ref['theorem']['bare_max_eV_new'],ls='--',color='grey',label='R07: isotropic S, $\\sigma=0.5$')
ax.scatter([S0],[S_fixed_bare],s=40,marker='o',label='Anisotropic S at 0.4')
ax.scatter([S0],[baseline['bare_forward_eV']],s=55,marker='D',label='New one-pole explicit design')
ax.set(xlabel='Longitudinal Gaussian width',ylabel='Bare optical energy at $q\\to0$ (eV)',title='R08: anisotropic Gaussian reduces the forward bare-stiffness cost')
ax.legend(fontsize=7.5,loc='upper right');fig.tight_layout();fig.savefig(FIG/'r08_anisotropy_reduction.pdf');fig.savefig(FIG/'r08_anisotropy_reduction.png',dpi=170);plt.close(fig)

ss=np.linspace(.18,.9,145)
optcurve=[]
for s in ss:
    try:
        o=optimal_pole(s,SP,wtarget)
        optcurve.append([s,o['bare_forward_eV'],o['pole_eV'],o['lambda0']])
    except ValueError:continue
with (RES/'r08_onepole_optimize.csv').open('w',newline='') as fcsv:
    wr=csv.writer(fcsv);wr.writerow(['sigma_x','best_bare_eV','Omega_eV','lambda0']);wr.writerows(optcurve)
fig,ax=plt.subplots(figsize=(8,4.6))
aa=np.asarray(optcurve)
ax.plot(aa[:,0],aa[:,1],lw=2,label='At least 1.0200 worst-flux witness')
ax.scatter([pole_opt['sx']],[pole_opt['bare_forward_eV']],label='Numerical optimum at fixed transverse width',s=70)
ax.scatter([S0],[baseline['bare_forward_eV']],label='Explicit rational-parameter design',marker='D')
ax.set(xlabel='Longitudinal Gaussian width',ylabel='Optimized forward bare optical energy (eV)',title='R08: one-pole constrained minimization (not a material $T_c$)')
ax.legend(fontsize=8);fig.tight_layout();fig.savefig(FIG/'r08_onepole_optimum.pdf');fig.savefig(FIG/'r08_onepole_optimum.png',dpi=170);plt.close(fig)

fig,ax=plt.subplots(figsize=(8,4.4))
arr=np.array([d['chi_static'] for d in qtest]);db=np.array([d['chi_dynamic'] for d in qtest]);xx=np.arange(len(qtest))
ax.plot(xx,arr,'o-',label='Static Lindhard $\\chi(q,0)$')
for j,lab in enumerate(['$\\nu_1/2$','$\\nu_1$','$2\\nu_1$','$4\\nu_1$']):ax.plot(xx,db[:,j],'.-',label=lab)
ax.set(xlabel='Sampled reciprocal-grid transfer index',ylabel='Electronic susceptibility (1/eV)',title='R08: positive dynamic Lindhard response bounded by its static value')
ax.legend(fontsize=7);fig.tight_layout();fig.savefig(FIG/'r08_dynamic_lindhard.pdf');fig.savefig(FIG/'r08_dynamic_lindhard.png',dpi=170);plt.close(fig)

macros={
'REightSigmaX':f'{S0:.2f}', 'REightSigmaTrans':f'{SP:.2f}',
'REightPoleMeV':f'{PH*1000:.3f}', 'REightLambda':f'{LAMBDA:.3f}',
'REightWitness':f'{baseline["W"]:.9f}', 'REightWorstWitness':f'{baseline["W_worst_flux"]:.9f}',
'REightHeatPeak':f'{baseline["H0"]:.8f}', 'REightBare':f'{baseline["bare_forward_eV"]:.9f}',
'REightTunedBare':f'{tuned["bare_forward_eV"]:.9f}',
'REightTunedPeak':f'{tuned["H0"]:.9f}',
'REightFixedSBare':f'{S_fixed_bare:.9f}',
'REightFixedSWitness':f'{S_fixed_witness:.9f}',
'REightBaselinePercent':f'{100*(1-baseline["bare_forward_eV"]/ref["theorem"]["bare_max_eV_new"]):.3f}',
'REightOptimBare':f'{pole_opt["bare_forward_eV"]:.9f}',
'REightOptimSX':f'{pole_opt["sx"]:.9f}',
'REightOptimPoleMeV':f'{pole_opt["pole_eV"]*1000:.6f}',
'REightOptimLambda':f'{pole_opt["lambda0"]:.9f}',
'REightWeightedRayleigh':f'{weights[-1]["weighted_Rayleigh"]:.9f}',
'REightPeakSampledBare':f'{qmax_sample["bare_eV"]:.9f}'
}
(SRC/'r08_numbers.tex').write_text(''.join('\\newcommand{\\%s}{%s}\n'%(k,v) for k,v in macros.items()),encoding='utf8')
print(json.dumps({'S_fixedBare':S_fixed_bare,'explicit':baseline,'opt':pole_opt,'weights':weights[-1], 'qmax_sample':qmax_sample},indent=2))
