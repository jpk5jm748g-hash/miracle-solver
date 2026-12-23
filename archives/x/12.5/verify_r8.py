"""R8 local reproducibility: exact rational inequalities and independent float checks.
No external specialized solver; no physical measurements.
"""
import json, math, platform, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parent
D=json.loads((p/'r8_design.json').read_text())
def R(k): return F(D[k])
def arctan_bounds(x,n):
    s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)),F(0))
    t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(s,t),max(s,t)
a,b=arctan_bounds(F(1,5),32); c,e=arctan_bounds(F(1,239),12)
piL=16*a-4*e; piU=16*b-4*c
assert piL < piU and piU-piL < F(1,10**43)
# exact defined SI constants
h=F('6.62607015e-34'); kB=F('1.380649e-23')
m=R('mass_kg'); d=R('separation_m'); freq=R('frequency_Hz'); tb=R('bath_temperature_K'); Q=R('Q_target'); n0=R('initial_thermal_mean'); N=int(D['logical_aligned_spin_count_target']); mu=R('spin_moment_each_J_per_T')
x=h*freq/(2*kB*tb)
# coth x between 1/x and 1/x+x: multiply through sinh; coefficients nonnegative.
nplusL=1/(2*x); nplusU=nplusL+x/2
# one-period I and gamma: Lambda=2 pi^3 (n+.5) m f D^2/(h Q)*(1+3/16Q^2)
shape=1+3/(16*Q**2)
Llo=2*piL**3*nplusL*m*freq*d*d/(h*Q)*shape
Lhi=2*piU**3*nplusU*m*freq*d*d/(h*Q)*shape
Vlo=1-Lhi
assert Vlo>F(99,100)
# at midpoint I_mid / I_T = 1/2 + 1/(2 pi Q * shape)
Lmhi=Lhi*(F(1,2)+1/(2*piL*Q*shape))
# n_t <= n0 + n_B gamma T/2 <= n0 + nplusU*pi/Q
ntHi=n0+nplusU*piU/Q
FjointL=1-Lmhi/2-ntHi
assert FjointL>F('0.9965')
# sharp relaxed floor necessary Q at equilibrium V>=.99; log 100/99 series with tail
z=F(1,100); lsum=sum((z**j/F(j) for j in range(1,31)),F(0)); lhi=lsum+z**31/(31*(1-z))
qlower=4*piL**2*m*kB*tb*d*d/(h*h*lhi)
# cooled fixed-period for Q>=10^7: exp(-2pi/Q) >= 1-2pi/Q
qcool=qlower*(1-2*piU/F(10**7))
assert qcool>F('1.23e12')
# thermal exact necessary Q for one-period sine (cold start Q>=1e7)
qsin=2*piL**3*nplusL*m*freq*d*d/(h*lhi)*(1-2*piU/F(10**7))
assert qsin>F('1.94e12')
# prescribed vacuum mu0 illustrative approximation at 4 pi*1e-7, not SI exact
chi=R('abs_volume_susceptibility_nominal'); rho=R('density_kg_m3_nominal')
# ratio zeta G^2/k = chi*(m/rho)/(4 pi*1e-7) * m(2pi f)^2*d^2/(16 N^2 mu^2)
# simplify pi factor; for one spin
ratioL=chi*m*m*piL*freq**2*d*d/(16*F('1e-7')*rho*mu**2)
ratioU=chi*m*m*piU*freq**2*d*d/(16*F('1e-7')*rho*mu**2)
assert ratioL>25 and ratioU<36
ratio10hi=ratioU/N**2*(1+1/Q+1/(2*Q**2))**2
assert ratio10hi < F('0.36')
# dimensionless rank determinant, Q>=1000, monotone epsilon and ratio
qq=F(1000); eps=64/(3*qq)+128/(3*qq**2)
ranklower=F(1,4)-eps*(F(29,12)+1/(2*qq**2)); assert ranklower>F('0.19')
print('Exact rational certificates PASS: visibility, joint fidelity, Q floors, diamagnetic stiffness, two-duration rank.')
# float independent checks
m,d,freq,tb,Q,n0,mu,rho,chi=map(float,(m,d,freq,tb,Q,n0,mu,rho,chi))
h=float(h); kB=float(kB); hb=h/(2*math.pi); om=2*math.pi*freq; gamma=om/Q; T=1/freq; x0=math.sqrt(hb/(2*m*om)); nB=1/math.expm1(h*freq/(kB*tb)); mu0=4*math.pi*1e-7
f0=m*om**2*d/4
w=om**2+gamma**2/4
def path(t, dur=T): return d*math.sin(math.pi*t/dur)**2
def vel(t,dur=T): return d*math.pi/dur*math.sin(2*math.pi*t/dur)
def acc(t,dur=T): return 2*d*(math.pi/dur)**2*math.cos(2*math.pi*t/dur)
def force(t,dur=T): return m/2*(acc(t,dur)+gamma*vel(t,dur)+w*path(t,dur))
def delta(t,dur=T): return (path(t,dur)+1j*(vel(t,dur)+gamma*path(t,dur)/2)/om)/(2*x0)
I=m*d*d/(2*hb*om)*(3*w*T/8+math.pi**2/(2*T)); Imid=I/2+m*gamma*d*d/(4*hb*om)
Ifloat=quad(lambda t:abs(delta(t))**2,0,T,epsabs=1e-12)[0]
Imidfloat=quad(lambda t:abs(delta(t))**2,0,T/2,epsabs=1e-12)[0]
assert abs(Ifloat/I-1)<1e-12 and abs(Imidfloat/Imid-1)<1e-12
sol=solve_ivp(lambda t,y:np.array([-(gamma/2+1j*om)*y[0]+2j*force(t)*x0/hb]),(0,T),[0j],rtol=1e-11,atol=1e-11,dense_output=True)
ts=np.linspace(0,T,401); exact=np.array([delta(t) for t in ts]); err=float(np.max(np.abs(sol.sol(ts)[0]-exact))/np.max(np.abs(exact))); assert err<1e-9
# exact covariance rank-one correction at closure, use separate quadrature
fun=lambda t:gamma*np.exp((-gamma/2+1j*om)*t)*delta(t)
proj=quad(lambda t:fun(t).real,0,T,epsabs=1e-21)[0]+1j*quad(lambda t:fun(t).imag,0,T,epsabs=1e-21)[0]
L=(nB+.5)*gamma*I; Lactual=L+(n0-nB)*abs(proj)**2
nt=n0*math.exp(-gamma*T/2)+nB*(-math.expm1(-gamma*T/2)); Fjoint=(1+math.exp(-(nB+.5)*gamma*Imid))/2+1/(1+nt)-1
assert float(Llo)*(1-1e-10)<=L<=float(Lhi)*(1+1e-10)
assert Fjoint>=float(FjointL)
# exact response filters with independent floating integration of backward ODE
Bs=[];Cs=[];adj_errors=[]
for dur in (T,2*T):
    # dimensionless q/d to avoid absolute ODE tolerances swallowing nm scales
    s=solve_ivp(lambda t,y:[y[1],gamma*y[1]-w*y[0]+2*force(t,dur)/(m*d)],(dur,0),[0.,0.],rtol=1e-11,atol=1e-10,dense_output=True)
    C=quad(lambda t:float(s.sol(t)[0])**2*d*d,0,dur,epsabs=1e-28)[0]
    A=3*d*d*dur/8; B=math.pi**2*d*d/(2*dur)+w*A
    Bs.append(B);Cs.append(C);adj_errors.append(abs(C/A-1))
assert Bs[0]*Cs[1]-Bs[1]*Cs[0]>0
# finite-support spectral filter example: g'(t) etc; finite oscillator returns, continuum not
# Maxwell field jump cross-check and sheet power integration
G=f0/(N*mu); zeta=chi*m/rho/mu0; Gsingle=f0/mu; stiff=m*om**2; ratio=zeta*G*G/stiff
radius=(3*m/(4*math.pi*rho))**(1/3); a=float(R('spherical_current_sheet_radius_m')); B0=float(R('uniform_bias_T')); Rs=float(R('sheet_resistance_ohm_example'))
P=Rs*a*a/(mu0*mu0)*(6*math.pi*B0**2+10*math.pi/3*G*G*a*a)
K=lambda th:3*B0/(2*mu0)*math.sin(th)+5*G*a/(2*mu0)*math.sin(th)*math.cos(th)
Pquad=Rs*2*math.pi*a*a*quad(lambda th:K(th)**2*math.sin(th),0,math.pi)[0]
assert abs(Pquad/P-1)<1e-12
# verify normal and tangential boundary jumps for l=1,2
maxerr=0.
for th in np.linspace(.01,math.pi-.01,100):
    u=math.cos(th); si=math.sin(th)
    Ai=[-B0,-G/2]; pol=[u,(3*u*u-1)/2]; dp=[-si,-3*u*si]
    brin=btin=brout=btout=0.
    for l,A,pp,pd in zip((1,2),Ai,pol,dp):
        # evaluate analytic interior and exterior on boundary
        B=-l*A*a**(2*l+1)/(l+1)
        brin-=l*A*a**(l-1)*pp; btin-=A*a**(l-1)*pd
        brout+=(l+1)*B*a**(-l-2)*pp; btout-=B*a**(-l-2)*pd
    maxerr=max(maxerr,abs(brin-brout),abs((btout-btin)-mu0*K(th)))
assert maxerr<1e-12
Wcoh=gamma*hb*om*I/4
qlowf=float(qlower); qsinfloat=2*math.pi**3*(nB+.5)*m*freq*d*d/(h*(-math.log(.99)))
spin_rate_slack=(-math.log(.99)-L)/T
# R8 ideal simultaneous weak-measurement preparation model. Choose steady margin.
eta=0.9999; vtar=.5004; kmin=gamma*(nB+.5-vtar)/(4*eta*vtar**2-1); km=1.01*kmin
# stable positive root: 2c/(b+sqrt(b^2+4ac)) for a v^2+b v-c=0
c0=gamma*(nB+.5)+km; vstar=2*c0/(gamma+math.sqrt(gamma*gamma+16*eta*km*c0)); Kgain=4*eta*km*vstar*vstar/(2*.0005)
nprep=vstar-.5+4*eta*km*vstar*vstar/(gamma+2*Kgain)
assert nprep<.001
assert abs(4*eta*km*vstar*vstar+gamma*vstar-c0)<1e-12
sideband_max_Hz=4*freq*math.sqrt(.001*1.001)
prep_heat=hb*om*(nB-nprep)
# rigorous design bounds for ideal Gaussian prep at exactly k=.5 /s, K=1000 /s
# v <= .5004 follows by comparing monotone polynomial at this point, using gamma upper bound.
# n_B <= nplusU and gamma <= 2 piU f/Q
etaR=F('.9999'); vR=F('.5004'); kR=F('.5'); KR=F(1000)
gammaHi=2*piU*R('frequency_Hz')/R('Q_target')
assert kR*(4*etaR*vR*vR-1)>gammaHi*nplusU
prepUpper=vR-F(1,2)+4*etaR*kR*vR*vR/(2*KR)
assert prepUpper<F('.000651')
# directed decimal bounds stored as strings, not floats mistaken for certificates
def floor_decimal(x,places=20):
    y=x*10**places; i=y.numerator//y.denominator; return str(i)+'e-'+str(places)
def ceil_decimal(x,places=20):
    y=x*10**places; i=-(-y.numerator//y.denominator); return str(i)+'e-'+str(places)
Qvals=np.logspace(7,14,500); Lcurve=(nB+.5)*2*np.pi**3*m*freq*d*d/(h*Qvals)*(1+3/(16*Qvals**2)); floor= m*kB*tb*d*d/(hb**2*Qvals)
plt.figure(figsize=(7.2,4.2)); plt.semilogx(Qvals,np.exp(-Lcurve),label='One-period pulse (thermal lower bound)',lw=2); plt.semilogx(Qvals,np.exp(-floor),'--',label='Equilibrium relaxed upper bound',lw=1.7);plt.axhline(.99,ls=':',color='black',label='99% target');plt.axvline(Q,ls=':',color='gray',label='R8 target Q');plt.xlabel('Mechanical quality factor Q');plt.ylabel('Closed Ramsey visibility');plt.ylim(-.02,1.03);plt.grid(alpha=.2);plt.legend(loc='lower right',fontsize=8);plt.tight_layout();plt.savefig(p/'r8_visibility.pdf');plt.close()
fig,ax=plt.subplots(figsize=(7.2,3.8));ax.plot(ts/T,[path(t)/d for t in ts],label='Separation / peak',lw=2);ax.plot(ts/T,[force(t)/f0 for t in ts],'--',label='Branch force / reference',lw=1.7);ax.set(xlabel='Normalized duration',ylabel='Normalized displacement / force',ylim=(-.04,1.08));ax.legend(loc='lower center');ax.grid(alpha=.2);fig.tight_layout();fig.savefig(p/'r8_trajectory.pdf');plt.close(fig)
res={
 'scope': 'analytic model target, not measurement; rational assertions distinct from floating checks; mu0 nominal 4*pi*1e-7 approximation',
 'versions':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__},
 'rational_directed_decimal_bounds':{'thermal_L_lo':floor_decimal(Llo),'thermal_L_hi':ceil_decimal(Lhi),'visibility_lo':floor_decimal(Vlo),'joint_fidelity_lo':floor_decimal(FjointL),'equilibrium_Q_lo':floor_decimal(qlower,6),'cooled_one_period_Q_lo':floor_decimal(qsin,6),'ideal_preparation_occupation_hi':ceil_decimal(prepUpper)},
 'rational_enclosures':{'pi_width':float(piU-piL),'thermal_L_lower':float(Llo),'thermal_L_upper':float(Lhi),'visibility_lower_1_minus_L':float(Vlo),'joint_cat_fidelity_lower':float(FjointL),'equilibrium_Q_floor':float(qlower),'cooled_Q_floor_for_Q_ge_1e7':float(qcool),'cooled_one_period_Q_necessary_for_Q_ge_1e7':float(qsin),'single_spin_stiffness_ratio_lower':float(ratioL),'single_spin_stiffness_ratio_upper':float(ratioU),'ten_spin_worst_stiffness_ratio_upper':float(ratio10hi),'normalized_rank_determinant_lower':float(ranklower),'ideal_preparation_mean_upper':float(prepUpper)},
 'floating':{'mass_kg':m,'frequency_Hz':freq,'period_s':T,'x_zpf_m':x0,'mean_cat_at_peak':(d/(4*x0))**2*(1+1/(4*Q**2)),'bath_occupation':nB,'gamma_per_s':gamma,'thermal_exponent':L,'cold_start_exponent_exact':Lactual,'closed_visibility_conservative':math.exp(-L),'closed_visibility_cold_exact':math.exp(-Lactual),'peak_entangled_fidelity_lower_exponential':Fjoint,'peak_thermal_mean':nt,'one_period_Q_reference':qsinfloat,'force_N':f0,'single_spin_gradient_T_per_m':Gsingle,'ten_spin_gradient_T_per_m':G,'minimum_integer_spins_static':math.ceil(math.sqrt(float(ratioU))),'diamagnetic_ratio_ten_spins':ratio,'bare_trap_frequency_Hz':math.sqrt(1-ratio)*freq,'sphere_radius_m':radius,'common_bias_force_N':-zeta*B0*G,'sheet_power_W':P,'sheet_energy_one_cycle_J':P*T,'sheet_power_crosscheck_relative':abs(Pquad/P-1),'Maxwell_jump_max_abs_T':maxerr,'coherent_mechanical_dissipation_J':Wcoh,'spin_logical_T2_requirement_s':1/spin_rate_slack,'independent_spin_T2_requirement_s':N/spin_rate_slack,'ODE_relative_max_error':err,'quadrature_rel_error':abs(Ifloat/I-1),'adjoint_template_relative_errors':adj_errors,'preparation_model':{'efficiency':eta,'near_min_measurement_rate_per_s':km,'feedback_gain_per_s':Kgain,'conditional_variance':vstar,'unconditional_occupation':nprep,'sideband_linewidth_upper_Hz':sideband_max_Hz,'minimum_bare_mode_heat_reduction_J':prep_heat,'rational_example_measurement_rate_per_s':.5,'rational_example_feedback_gain_per_s':1000},'Q_comparison':[{'Q':float(q),'visibility_conservative':math.exp(-(nB+.5)*2*math.pi**3*m*freq*d*d/(h*float(q))*(1+3/(16*float(q)**2)))} for q in D['Q_comparison']]}}
(p/'r8_results.json').write_text(json.dumps(res,indent=2)+'\n')
# LaTeX results as explicit certificate statements, not rounded values claimed exact.
rows=[('Closed one-period visibility, certified lower','$>0.9902496$'),('Peak joint entangled-state fidelity, certified lower','$>0.9965$'),('Equilibrium relaxed necessary $Q$ (99\\% visibility)','$>1.23\\times10^{12}$'),('Cooled one-period necessary $Q$ ($Q\\ge10^7$)','$>1.94\\times10^{12}$'),('Zero-point displacement / mean branch occupation',f'{x0*1e12:.4f} pm / {(d/(4*x0))**2:.2f}'),('Thermal bath occupation / initial target',f'{nB:.2f} / {n0:g}'),('Reference force per branch',f'${f0/1e-18:.4f}\\times10^{{-18}}$ N'),('Single-spin / ten-spin gradient',f'${Gsingle/1e5:.4f}\\times10^5$ / ${G/1e4:.4f}\\times10^4$ T/m'),('Single-spin diamagnetic stiffness / total',f'{float(ratioU):.5f}'),('Minimum integer spins (static nominal model)',str(math.ceil(math.sqrt(float(ratioU))))),('Ten-spin stiffness fraction / bare frequency',f'{ratio:.5f} / {math.sqrt(1-ratio)*freq:.2f} Hz'),('Common bias force magnitude',f'${zeta*B0*G/1e-15:.3f}\\times10^{{-15}}$ N'),('Normal-resistive sheet power ($R_\\square=1$ m$\\Omega$)',f'{P:.6f} W'),('Mechanical coherent dissipation per closed cycle',f'${Wcoh/1e-39:.4f}\\times10^{{-39}}$ J'),('Required logical spin $T_2$ for total 99\\% target',f'{1/spin_rate_slack:.3f} s'),('Independent-spin $T_2$ for ten-spin logical target',f'{N/spin_rate_slack:.3f} s'),('Ideal feedback prep: $k=.5$ /s, $K=1000$ /s, $\\eta=.9999$','$n_{\\rm prep}<.000651$'),('Necessary ideal sideband optical linewidth / $2\\pi$',f'{sideband_max_Hz:.3f} Hz')]
assert float(Vlo)>0.9902496
lines=['\\begin{center}\\small\\begin{tabular}{p{.57\\linewidth}p{.34\\linewidth}}\\toprule','Metric & Result (model, not measurement)\\\\\\midrule']+[a+' & '+b+'\\\\' for a,b in rows]+['\\bottomrule\\end{tabular}\\end{center}']
(p/'r8_results.tex').write_text('\n'.join(lines)+'\n')
print(json.dumps(res,indent=2))
