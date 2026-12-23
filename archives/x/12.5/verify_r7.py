#!/usr/bin/env python3
"""R7 analytic certificates and transparent finite-model numerical checks.
No device calibration, experiment, external solver, or full-wave FEM is performed.
"""
from fractions import Fraction as F
from math import isqrt, pi, sqrt, exp, expm1, log
from pathlib import Path
import json, sys
import numpy as np
import scipy
from scipy.special import spherical_jn, spherical_yn
from scipy.linalg import solve_continuous_lyapunov, eigh
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
D=json.loads((ROOT/'r7_design.json').read_text())

def frac(x): return F(str(x))
def cert(lo,hi):
    assert lo<=hi
    return {'lower_fraction':str(lo),'upper_fraction':str(hi),'lower_display':float(lo),'upper_display':float(hi)}
def sqrt_bounds(q,scale=10**18):
    n=isqrt(q.numerator*scale**2//q.denominator)
    l,h=F(n,scale),F(n+1,scale)
    assert l*l<=q<h*h
    return l,h

gamma=frac(D['intrinsic_mechanical_decay_Hz']); a=frac(D['intrinsic_optical_decay_Hz']); G=frac(D['linearized_coupling_reference_Hz']); xref=frac(D['external_coupling_reference_Hz']); Om=frac(D['mechanical_frequency_Hz']); eta=frac(D['detector_efficiency'])
A=gamma+a; B=4*G**2+gamma*a
xl,xh=sqrt_bounds(A*B/gamma)
sl,sh=sqrt_bounds(gamma*A*B)
pfl=4*eta*G**2/(gamma*A+B+2*sh); pfh=4*eta*G**2/(gamma*A+B+2*sl)
assert 0<pfl<=pfh<eta
cap=Om*frac(D['max_total_optical_linewidth_over_mechanical_frequency'])-a
assert xl<cap
c=a*a+4*Om**2; K=4*G**2*(xref*xref+2*a*xref+c)/xref
b=A
d4=gamma; d3=gamma*(3*a+b); d2=K+gamma*(c+2*a*a+3*a*b); d1=gamma*a*c+b*(K+gamma*(c+2*a*a)); d0=b*gamma*a*c
poly=lambda x: 2*d4*x**4+d3*x**3-d1*x-2*d0
left,right=F(0),F(1)
while poly(right)<0: right*=2
for _ in range(140):
    mid=(left+right)/2
    if poly(mid)<0: left=mid
    else: right=mid
assert poly(left)<=0<=poly(right)
# Use the exact derivative sign to certify a boundary solution if applicable.
if poly(cap)<=0: lo=hi=cap
else: lo,hi=left,right
recip=lambda x:d4*x*x+d3*x+d2+d1/x+d0/x**2
fixedpower=lambda x:eta*K/recip(x)
fp_lower=fixedpower((lo+hi)/2)
fp_upper=eta*K/(d4*lo*lo+d3*lo+d2+d1/hi+d0/(hi*hi))
assert 0<fp_lower<=fp_upper<eta
# Continuous 2-mode covariance integral cross-check, no cutoff or adiabatic elimination.
xf=float((xl+xh)/2); g=float(G); gam=float(gamma); ai=float(a); k=ai+xf
M=np.array([[-gam/2,-g],[g,-k/2]])
S=solve_continuous_lyapunov(M,-np.diag([1.,0.]))
prob_float=float(eta)*xf*S[1,1]
print("Lyapunov probability, exact",prob_float,float(pfl),"difference",abs(prob_float-float(pfl))); assert abs(prob_float-float(pfl))<1e-9
assert abs(gam*S[0,0]+k*S[1,1]-1)<1e-9
trans={'fixed_G_external_Hz':cert(xl,xh),'fixed_G_detection':cert(pfl,pfh),'fixed_power_root_Hz':cert(left,right),'fixed_power_constrained_external_Hz':cert(lo,hi),'fixed_power_detection':cert(fp_lower,fp_upper),'fixed_power_cap_Hz':str(cap),'cap_active':lo==hi==cap,'reference_G_Hz':str(G),'fixed_G_float_Lyapunov_probability':prob_float,'fixed_G_float_energy_balance_residual':abs(gam*S[0,0]+k*S[1,1]-1)}
# Exact two-sided unitary-recovery certificate for loss-only Kerr gate.
mu=F(D['cat_mean']); pmax=F(1,2*isqrt(mu.numerator)); assert isqrt(mu.numerator)**2==mu
loss_cases=[]
for et in [F(99999,100000),F(999,1000)]:
    t=F(1,10000); missed=(1-et)*mu*t
    # e^-L >=1-L >=1-a/(1-t); e^-a <=1-a+a^2/2.
    low=max(F(0),1-missed/(1-t)); high=pmax+(1-pmax)*(1-missed+missed**2/2)
    assert low<=high<=1
    loss_cases.append({'eta':str(et),'gamma_T':str(t),'a':str(missed),'poisson_pmax_upper':str(pmax),'optimal_unitary_fidelity':cert(low,high)})
# Same-sign inverse gate phase identity, exact integer congruences (the proof covers all n).
for n in range(10001): assert (n*n+n)%2==0
# Rational certificate for failure of the selected weak-Kerr large-cat design.
eps=frac(D['maximum_weak_Kerr_ratio_chi_mu_over_Omega']); ethyp=frac(D['intrinsic_bath_monitor_efficiency_hypothetical'])
# pi>3 gives a conservative exact lower bound on a.
weak_a=(1-ethyp)*3*gamma*mu**2/(2*eps*Om)
assert weak_a>100
weak_upper=pmax+(1-pmax)*F(1,2**100) # e^(-a)<2^-100
# Interacting spectral response example: three-level parity-symmetric surrogate.
R=F(1,3); E=F(1,20); gap=F(2); c2=-F(1,2); c4=F(9,80)
rem=gap/4*(E/R)**6/(1-(E/R)**2); eapp=c2*E**2+c4*E**4
Hd=np.diag([0.,2.,5.]); Dip=np.array([[0.,1.,0.],[1.,0.,.5],[0.,.5,0.]])
ee=float(eigh(Hd-float(E)*Dip,eigvals_only=True)[0]); assert float(eapp-rem)<ee<float(eapp+rem)
response={'E':str(E),'c2':str(c2),'c4':str(c4),'remainder_upper':str(rem),'eigenvalue_interval':cert(eapp-rem,eapp+rem),'float_ground_energy':ee,'scope':'three-level parity-symmetric synthetic check, not an electronic-structure computation'}
# Electrostatic local-field test, units 3 eps0=1, rho=d=Delta=1.
E0=F(1,10); aa=F(2); bb=F(4); cc=F(12); LL=1+aa
Eapp=E0/LL+bb*E0**3/LL**4
Papp=aa/LL*E0-bb/LL**4*E0**3
Pr=bb*abs(Eapp**3-(E0/LL)**3)+cc*abs(Eapp)**5
root=brentq(lambda x:x+2*x/sqrt(1+4*x*x)-float(E0),0,float(E0),xtol=1e-15)
Pval=2*root/sqrt(1+4*root**2)
assert abs(Pval-float(Papp))<float(Pr)
localfield={'normalized_external_E':str(E0),'cubic_P':str(Papp),'absolute_remainder_upper':str(Pr),'P_interval':cert(Papp-Pr,Papp+Pr),'internal_field_float':root,'P_float':Pval}
# Open linear lossless Maxwell sphere, finite partial-wave numerical benchmark.
size=2*pi*D['sphere_benchmark_radius_m']/D['wavelength_m']; mr=D['sphere_benchmark_refractive_index']
ells=np.arange(1,9)
def psi(l,z): return z*spherical_jn(l,z)
def psip(l,z): return spherical_jn(l,z)+z*spherical_jn(l,z,True)
def xi(l,z): return z*(spherical_jn(l,z)+1j*spherical_yn(l,z))
def xip(l,z): return spherical_jn(l,z)+1j*spherical_yn(l,z)+z*(spherical_jn(l,z,True)+1j*spherical_yn(l,z,True))
ac=(mr*psi(ells,mr*size)*psip(ells,size)-psi(ells,size)*psip(ells,mr*size))/(mr*psi(ells,mr*size)*xip(ells,size)-xi(ells,size)*psip(ells,mr*size))
bc=(psi(ells,mr*size)*psip(ells,size)-mr*psi(ells,size)*psip(ells,mr*size))/(psi(ells,mr*size)*xip(ells,size)-mr*xi(ells,size)*psip(ells,mr*size))
Qext=2/size**2*np.sum((2*ells+1)*(ac+bc).real); Qsca=2/size**2*np.sum((2*ells+1)*(abs(ac)**2+abs(bc)**2)); QR=8/3*size**4*((mr**2-1)/(mr**2+2))**2
assert abs(Qext-Qsca)<1e-12
mie={'size_parameter':size,'lmax':8,'Qext_partial':float(Qext),'Qsca_partial':float(Qsca),'Qrayleigh':QR,'relative_Rayleigh_difference':float(abs(QR-Qsca)/Qsca),'partial_energy_residual':float(abs(Qext-Qsca)),'scope':'floating partial waves; no certified tail'}
# Nonlinear continuum: exact bound and optional discrete midpoint consistency check.
weight=1/(1+(F(1,5)/(2-F(1,5)))**2); surv=(2*weight-1)**2
assert weight==F(81,82) and surv==F(1600,1681)
continuum={'weight_lower':str(weight),'uniform_survival_lower_fraction':str(surv),'uniform_survival_lower_display':float(surv),'finite_bath_checks':[]}
for nb in (4,8,16):
    # n=2, symmetric occupation basis, midpoint frequencies, norm of g fixed .1
    modes=nb+1; basis=[]
    for j in range(modes):
        for k2 in range(j,modes):
            occ=[0]*modes; occ[j]+=1; occ[k2]+=1; basis.append(tuple(occ))
    idx={q:i for i,q in enumerate(basis)}; H=np.zeros((len(basis),len(basis))); ws=[1.]+[(2*j+1)/nb for j in range(nb)]
    for col,q in enumerate(basis):
        H[col,col]=np.dot(ws,q)+q[0]**2
        for j in range(1,modes):
            for src,dst in ((0,j),(j,0)):
                if q[src]:
                    new=list(q); new[src]-=1; new[dst]+=1
                    H[idx[tuple(new)],col]+=.1/sqrt(nb)*sqrt(q[src]*(q[dst]+1))
    assert np.linalg.norm(H-H.T)<1e-14
    eig,vec=eigh(H); weights=abs(vec[0,:])**2
    tv=np.linspace(0,100,1001); prob=abs(np.exp(-1j*np.outer(tv,eig))@weights)**2
    assert min(prob)>=float(surv)-1e-10
    continuum['finite_bath_checks'].append({'modes':nb,'dimension':len(basis),'largest_eigen_weight':float(weights[-1]),'minimum_sampled_survival':float(min(prob))})
# Exact allocation and exponent for calibrated count contrast.
w=[-1,2,-1]; ct=[F(0),F(1,2),F(3,4)]; lam=F(1,5); errors=[F(1,1000)]*3; ns=[40000,80000,40000]
assert sum(w)==0 and sum(i*v for i,v in enumerate(w))==0
margin=lam*sum(x*y for x,y in zip(w,ct))-2*sum(abs(x)*y for x,y in zip(w,errors)); denom=sum(F(x*x,n) for x,n in zip(w,ns)); exponent=margin**2/(2*denom)
assert margin==F(21,500) and exponent==F(441,50)
# Rigorous upper for exp(-exponent) from positive Taylor partial sum for exp(exponent).
term=F(1); etay=term
for j in range(1,81): term*=exponent/j; etay+=term
risk_upper=1/etay
assert risk_upper<F(15,100000)
# Dimensional engineering ledger; values are estimates from the input targets.
hbar=1.054571817e-34; hh=6.62607015e-34; kb=1.380649e-23; lightspeed=299792458.; Omang=2*pi*float(Om); m=D['mechanical_mass_kg']; wavelength=D['wavelength_m']; nu=lightspeed/wavelength; nul=nu-float(Om)
xz=sqrt(hbar/(2*m*Omang)); beta=sqrt(float(mu)); dcat=4*xz*beta; mutarget=(D['target_spatial_separation_m']/(4*xz))**2
nref=(float(G)/D['single_photon_coupling_Hz'])**2
power=hh*nul*nref*( (2*pi*(float(a)+float(xref))/2)**2 + Omang**2)/(2*pi*float(xref))
chi_cap=float(eps*Om/mu); TK=1/(4*chi_cap); Tcold=D['cold_temperature_K']; Thot=D['warm_temperature_K']; nthermal=1/expm1(hh*float(Om)/(kb*Tcold))
ledger={'x_zpf_m':xz,'cat_separation_m':dcat,'mean_occupation_for_1nm':mutarget,'mechanical_harmonic_energy_J':hbar*Omang*float(mu),'ring_FSR_Hz':lightspeed/(2*pi*D['ring_radius_m']*D['group_index_target']),'intrinsic_optical_Q_target':nu/float(a),'intrinsic_mechanical_Q_target':float(Om/gamma),'g0_gradient_Hz_per_m':D['single_photon_coupling_Hz']/xz,'reference_photon_number':nref,'incident_pump_W_at_reference':power,'chi_over_2pi_cap_Hz':chi_cap,'minimum_cat_gate_time_s':TK,'gamma_T_at_min_gate':2*pi*float(gamma)*TK,'thermal_occupation_at_target_T':nthermal,'carnot_work_per_cold_heat_J_per_J':Thot/Tcold-1,'scope':'target-derived dimensional estimates, not device simulation or measurements'}
results={'environment':{'python':sys.version.split()[0],'numpy':np.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__},'scope':'Exact fractions / analytic inequalities separate from finite floating checks and synthetic engineering ledger. No external solver.', 'transduction':trans,'loss_only_kerr':loss_cases,'weak_Kerr_large_cat':{'a_lower_using_pi_gt_3':str(weak_a),'a_lower_display':float(weak_a),'unitary_fidelity_upper_fraction':str(weak_upper),'unitary_fidelity_upper_display':float(weak_upper),'hypothetical_intrinsic_monitor_eta':str(ethyp)},'response_example':response,'nonlinear_local_field':localfield,'open_Maxwell_sphere':mie,'nonlinear_continuum':continuum,'collapse_contrast':{'allocation':ns,'margin':str(margin),'exponent':str(exponent),'risk_upper_fraction':str(risk_upper),'risk_upper_display':float(risk_upper)},'engineering_ledger':ledger}
(ROOT/'r7_results.json').write_text(json.dumps(results,indent=2)+'\n')
# Figure: distinction of the two port optimizations and validity cap.
xx=np.geomspace(1e5,1e9,500); prob1=4*float(eta)*float(G)**2*xx/((float(gamma)+float(a)+xx)*(4*float(G)**2+float(gamma)*(float(a)+xx)))
Kf=float(K); g2=Kf*xx/(xx**2+2*float(a)*xx+float(c)); prob2=float(eta)*g2*xx/((float(gamma)+float(a)+xx)*(g2+float(gamma)*(float(a)+xx)))
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(7.0,3.5),layout='constrained'); ax.semilogx(xx/1e6,prob1,label='Fixed linearized G',color='#18679b',lw=2); ax.semilogx(xx/1e6,prob2,label='Fixed incident optical power',color='#bd6c27',lw=2); ax.axvline(float(cap)/1e6,ls='--',color='#606060',label='Design linewidth cap'); ax.axvspan(float(cap)/1e6,1e3,color='#888888',alpha=.10); ax.plot(float((xl+xh)/2)/1e6,float(pfl),'o',color='#18679b'); ax.plot(float((lo+hi)/2)/1e6,float(fp_lower),'o',color='#bd6c27'); ax.set(xlabel='External optical linewidth / (2π) [MHz]',ylabel='Eventual detection probability',ylim=(0,1.02),xlim=(.1,1000)); ax.legend(loc='lower left',fontsize=8); ax.grid(alpha=.15); fig.savefig(ROOT/'r7_port_optimum.pdf'); plt.close(fig)
# Generate paper table from actual executed results.
def pct(x): return f'{100*float(x):.8f}\\%'
tex=r'''\begin{center}
\small
\begin{tabular}{p{.49\linewidth}p{.42\linewidth}}\toprule
Quantity & Executed result (synthetic reference)\\\midrule
'''
rows=[('Fixed-$G$ optimum external rate / $2\\pi$',f'{float(xl)/1e6:.6f} MHz'),('Fixed-$G$ maximum detection',pct(pfl)),('Fixed-power optimum, design cap enforced',f'{float(lo)/1e6:.6f} MHz; {pct(fp_lower)}'),('Fixed-power unconstrained optimizer',f'{float(left)/1e6:.6f} MHz'),('Loss-only $\\mu=85849$, $\\gamma T=10^{-4}$, $\\eta=.99999$',f'{pct(F(loss_cases[0]["optimal_unitary_fidelity"]["lower_fraction"]))} to {pct(F(loss_cases[0]["optimal_unitary_fidelity"]["upper_fraction"]))}'),('Same loss-only gate, $\\eta=.999$',f'{pct(F(loss_cases[1]["optimal_unitary_fidelity"]["lower_fraction"]))} to {pct(F(loss_cases[1]["optimal_unitary_fidelity"]["upper_fraction"]))}'),('Zero-point position and cat separation',f'{xz*1e15:.4f} fm; {dcat*1e12:.4f} pm'),('Mean occupation required for 1 nm',f'{mutarget:.5g}'),('Mechanical frequency / decay quality factor',f'{ledger["intrinsic_mechanical_Q_target"]:.3g}'),('Optical reference incident power',f'{power*1e3:.6f} mW'),('Intracavity reference photon number',f'{nref:.0f}'),('Weak Kerr cap $\\chi/2\\pi$, shortest cat gate',f'{chi_cap:.5f} Hz; {TK*1e3:.6f} ms'),('Weak Kerr, hypothetical intrinsic monitor $\\eta=.999$',f'unitary fidelity $< {pct(weak_upper+F(1,10**10))}$'),('Thermal occupancy at 10 mK',f'{nthermal:.8f}'),('Carnot minimum work per cold heat',f'{ledger["carnot_work_per_cold_heat_J_per_J"]:.0f} J/J'),('Undamped interacting continuum survival floor',r'$1600/1681$'),('Calibrated 160000-count error upper',f'{float(risk_upper):.6g}'),('Mie benchmark $Q_{{\\rm sca}}$ (partial, $l\\le8$)',f'{Qsca:.8g}'),('Mie extinction/scattering partial residual',f'{abs(Qext-Qsca):.3g}')]
for key,val in rows: tex+=key+' & '+val+r'\\'+'\n'
tex+=r'''\bottomrule\end{tabular}
\end{center}
\begin{figure}[htbp]\centering
\includegraphics[width=.88\linewidth]{r7_port_optimum.pdf}
\caption{Exactly optimized two-mode detection in two distinct resource conventions. The shaded region lies beyond the chosen linewidth restriction; the linearized model is not thereby certified for the actual ring. The figure is a floating illustration of the analytic objectives.}
\end{figure}
The port optimization intervals are stored as exact fractions; displayed decimals are rounded, not interval endpoints. The weak-Kerr design misses the requested high-fidelity cat target even with the hypothetical intrinsic monitor: the upper bound is below 0.171 percent for the stated loss-only unitary-feedback protocol. At the stated mass and frequency the target cat is only a few picometres apart. Neither a large occupation nor a successful single-phonon detector is evidence of a nanometre-scale macroscopic superposition. The design's total electrical and cryogenic cost remains unknown. The incident optical power is delivered optical power before wall-plug loss; cold heat load is not given, so the refrigerator work cannot be computed from its Carnot coefficient alone. The nominal ring dimensions give an approximate free spectral range, not a Maxwell eigenmode computation.
'''
(ROOT/'r7_results.tex').write_text(tex)
print('PASS exact square-root, optimum, fidelity, spectral response, electrostatic, survival and count certificates')
print('PASS finite-model Lyapunov, Mie, electronic and continuum cross-checks')
print(json.dumps({'transduction':{k:v for k,v in trans.items() if not isinstance(v,dict)},'fixed_G_external_Hz':float(xl),'fixed_G_P':float(pfl),'fixed_power_external_Hz':float(lo),'fixed_power_P':float(fp_lower),'unconstrained_fixed_power_Hz':float(left),'loss_cases':[{ 'eta':v['eta'],'low':v['optimal_unitary_fidelity']['lower_display'],'high':v['optimal_unitary_fidelity']['upper_display']} for v in loss_cases], 'weak_a_lower':float(weak_a),'weak_fidelity_upper':float(weak_upper),'cat_size_m':dcat,'target_mu_for_nm':mutarget,'pump_W':power,'risk_upper':float(risk_upper)},indent=2))
