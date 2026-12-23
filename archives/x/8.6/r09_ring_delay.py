"""Rational certificate for the exact delayed ring, and physical-unit design targets."""
from r09_certificate import *
from math import isqrt, pi, sqrt

def sqrt_lower(x,d=18):
    q=10**d; return F(isqrt(x.numerator*q*q//x.denominator),q)
def sqrt_upper(x,d=18): return sqrt_lower(x,d)+F(1,10**d)
T=F(1,10); d=design(T,12); A=sqrt_upper(d['A2']); tau=F(1,200000000); a=k/2
# e=i A y(t/T); e is extended by zero and is continuous at endpoints.
y=scale(add(scale(der(f),1/T),scale(f,a)),1/g)
# total variation of f is 2; exact positive integral of f.
L0=A*(2+a*T*val(integ(f),F(1)))/g
lo,hi=envelope(der(y),10); L1=A*max(-lo,hi)
lo,hi=envelope(der(der(y)),10); TV=A/T*(max(-lo,hi)+abs(val(der(y),F(0)))+abs(val(der(y),F(1))))
err=g*g*tau*tau/(8*a)*(a*a*L0+2*a*L1+TV)
M=800
# Free ring tail after M full passes, no external return. exp(-k*M*tau/2)<1e-8.
z=k*M*tau/2
from math import factorial
assert sum(z**j/factorial(j) for j in range(41))>10**8
flush_tail=F(1,10**8)
amp=sqrt_lower(d['eta_read'])-err-flush_tail
assert amp>0
eta_leg=amp*amp*(1-r)/(1+r)*trans
pop=eta_leg*eta_leg*(1-gs*Ts)
Favg=(3+pop+2*sqrt_lower(pop)*(1-gp*Ts))/6
assert pop>F(99,100)
N=32; tc=tau/N; cellerr=err/N**2
cellamp=sqrt_lower(d['eta_read'])-cellerr-flush_tail
cellleg=cellamp**2*(1-r)/(1+r)*trans
cellpop=cellleg**2*(1-gs*Ts)
cellF=(3+cellpop+2*sqrt_lower(cellpop)*(1-gp*Ts))/6
# General trace-norm stability, conservative bound (not actual hardware deviations).
cycle_time=2*(T+M*tau)+Ts
h_err=F(1,1000); d_err=F(1,2000)
trace_err=2*(h_err+d_err)*cycle_time
robust=cellpop-trace_err
assert robust>F(99,100)
# Required physical scales from a separate literature proxy (not a fitted actual device).
c0=299792458.; lam=1537.8e-9; w0=2*pi*c0/lam; gamma=1/142e-6; ng=4.; tau_sec=float(tau)/gamma; R=c0*tau_sec/(2*pi*ng)
kphys=float(k)*gamma; ki_phys=float(ki)*gamma; ke_phys=float(ke)*gamma
Q_i=w0/ki_phys; Q_loaded=w0/kphys
m=96; n_eff=m*lam/(2*pi*R)
P=177.; load=0.4; Qobs=82000.; g1_est=sqrt((P-1)*gamma*(w0/Qobs)/4)
Ci_screen=32*(P-1)/(1-load); bmax_screen=(sqrt(1+Ci_screen)-1)/(sqrt(1+Ci_screen)+1)
C_req=4*sqrt(.99)/(1-sqrt(.99))**2
physical=dict(wavelength_nm=lam*1e9,gamma_per_s=gamma,G_collective_over_2pi_Hz=float(g)*gamma/(2*pi),g1_target_over_2pi_Hz=float(g)*gamma/sqrt(32)/(2*pi),g1_proxy_over_2pi_Hz=g1_est/(2*pi),h_over_2pi_Hz=float(h)*gamma/(2*pi),parasitic_squared_dipole_ratio_proxy=32*float(h/g)**2,kappa_i_over_2pi_Hz=ki_phys/(2*pi),kappa_e_over_2pi_Hz=ke_phys/(2*pi),Q_intrinsic=Q_i,Q_loaded=Q_loaded,loop_radius_um=R*1e6,group_index_target=ng,phase_index_target=n_eff,azimuthal_mode=m,roundtrip_ps=tau_sec*1e12,roundtrip_external_power=float(ke/k)*(-__import__('math').expm1(-kphys*tau_sec)),roundtrip_intrinsic_power=float(ki/k)*(-__import__('math').expm1(-kphys*tau_sec)),local_loop_rate_per_s=float(g*g*tau)*gamma,local_cell_total_guided_rate_per_s=float(g*g*tc)*gamma,cell_delay_fs=float(tc)/gamma*1e15,cell_external_power=float(ke/k)*(-__import__('math').expm1(-kphys*float(tc)/gamma)),cell_intrinsic_power=float(ki/k)*(-__import__('math').expm1(-kphys*float(tc)/gamma)),pulse_us=float(T)/gamma*1e6,read_window_us=float(T+M*tau)/gamma*1e6,hold_us=float(Ts)/gamma*1e6,control_Omega_over_2pi_Hz=sqrt(float(d['Omega2_upper']))*gamma/(2*pi),spin_population_rate_per_s=float(gs)*gamma,hold_coherence_rate_per_s=float(gp)*gamma,actual_published_device_ceiling_ideal_cycle_at_fixed_port=load**2,proxy_Ci_32=Ci_screen,proxy_optimized_cycle=bmax_screen*bmax_screen,required_Ci_for_99pct=C_req)
res=dict(delay_certificate={k:exact(v) for k,v in dict(tau=tau,drain_roundtrips=F(M),read_window=T+M*tau,tail_amplitude_upper=flush_tail,amplitude_error_upper=err,eta_read_lower=amp*amp,eta_leg_lower=eta_leg,cycle_lower=pop,fidelity_lower=Favg,L1_e=L0,L1_derivative=L1,TV_derivative=TV).items()},symmetric_cell_certificate={k:exact(v) for k,v in dict(N=F(N),cell_delay=tc,amplitude_error_upper=cellerr,eta_leg_lower=cellleg,cycle_lower=cellpop,fidelity_lower=cellF,full_cycle_time=cycle_time,extra_H_error=h_err,extra_Lindblad_norm_squared=d_err,trace_error_upper=trace_err,robust_population_lower=robust).items()},physical_proxy=physical,disclaimer='Exact delayed scalar ring network with reset/decoupling at T and reciprocal matched write, not a full Maxwell or Er-specific solution. Physical scale numbers are design proxies.')
(ROOT/'r09_ring_delay.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
