"""R02 outward interval arithmetic for the finite-C driven stochastic bounds.
No Monte Carlo, quantum-noise approximation, or measured process data.
All inequalities are for the declared classical white-noise model.
"""
import json
from pathlib import Path
from mpmath import iv
iv.dps=45
I=iv.mpf
ROOT=Path(__file__).resolve().parents[1]
h=I('6.62607015e-34'); e=I('1.602176634e-19'); kb=I('1.380649e-23'); T=I('4.2'); Ic=I('0.0001'); beta=I('0.5'); a=h/(4*iv.pi*e); EJ=a*Ic; theta=kb*T/EJ
mu=I('0.733'); assert mu.a>(iv.sqrt(3)-1).b
S=I('.5'); r=I('.68'); R=I('1.55'); D=I('2.08'); H=I('63'); g=I('.093'); ell=I('.414'); c=I('.078'); lo=I('.395'); hi=I('.628')
assert 0<r.a<R.a<D.a<iv.pi.a
m=iv.sin(D)/D; u=(1-iv.cos(D))/D**2
# W lower/upper in Q=x^2+v^2/2 metric. Strict 2x2 positive definiteness.
def pd(a,b,d):
 assert a.a>0 and d.a>0 and (a*d-b*b).a>0,(a,b,d)
w12=g/iv.sqrt(2)
pd(u+g-lo,w12,I('.5')-lo)
pd(hi-I('.5')-g,-w12,hi-I('.5'))
# Conservative derivative uses 1-2g <= actual 1-g.
# Matrix lower bound on -LW+2theta - ell*(v+2g*x)^2 >= c W.
pd(2*g*m-ell*(2*g)**2-c*(I('.5')+g),-ell*2*g*iv.sqrt(2)-c*w12,2*(1-2*g)-2*ell-c*I('.5'))
V=4*theta*(iv.exp(2*mu*S)-1)/(2*mu); q=I('.64'); lam=(1-q)/(2*V)
log_drive=-lam*R**2-I('.5')*iv.ln(q)+lam*iv.exp(2*mu*S)*r**2/q
log_exit=(R**2/2-(1-iv.cos(D)))/theta+H/beta
log_return=-ell*lo*r**2/theta+ell*hi*R**2*iv.exp(-c*H)/theta+2*ell/c*(1-iv.exp(-c*H))
terms=[iv.exp(z) for z in [log_drive,log_exit,log_return]]; err=sum(terms,I(0)); assert err.b<I('1.555e-13').a
# R01 3-JJ terminal interval, perturb by weighted radius .1; deterministic certificate supplied in R01.
def interval(s):
 x,y=s.strip('[]').split(',');return I([x.strip(),y.strip()])+I(['-1e-35','1e-35']) # enclose decimal serialization
cert=json.loads((ROOT/'data/interval_certificate.json').read_text()); rho=I('.05'); b=I('.55'); k=I('.4'); p0=iv.atan2(b,iv.sqrt(1-b*b)); Q=p0+2*iv.pi
p=[interval(z)+I([-1,1])*rho for z in cert['final_phase_intervals']]; v=[interval(z)+I([-1,1])*rho/iv.sqrt(beta) for z in cert['final_velocity_intervals']]
U=beta/2*sum(x**2 for x in v)+sum(iv.cos(Q)-iv.cos(x)-b*(x-Q) for x in p)+k/2*sum((p[j+1]-p[j])**2 for j in range(2)); B=2*(iv.sqrt(1-b*b)-b*iv.atan2(iv.sqrt(1-b*b),b)); assert U.b<B.a and all(x.a>(iv.pi-p0).b and x.b<(3*iv.pi-p0).a for x in p)
Vpertheta=4*(iv.exp(2*mu*17)-1)/(2*mu); goal=I('1e-12'); theta_needed=rho**2/(4*Vpertheta*(I('1.5')*iv.ln(2)-iv.ln(goal)))
Rsh=I('.5'); tau=a/(Ic*Rsh); C=beta*a/(Ic*Rsh**2); Qheat=EJ*24*iv.pi**2/(5*S)
res={'scope':'Exact inequalities under classical RCSJ white-noise model; interval arithmetic with mpmath.iv, not quantum or hardware BER.','theta':str(theta),'single_junction':{'S':str(S),'reset_radius':str(r),'drive_capture_radius':str(R),'idle_phase_limit':str(D),'idle_time':str(H),'gamma':str(g),'ell':str(ell),'c':str(c),'W_lower':str(lo),'W_upper':str(hi),'drive_q':str(q),'drive_tail':str(terms[0]),'idle_exit_tail':str(terms[1]),'idle_return_tail':str(terms[2]),'per_cycle_failure_upper':str(err),'status':'PASS: <1.555e-13 for the specified reset/basin contract; not individual pulse timing or loaded gate.'},'dimensional_example':{'R_ohm':str(Rsh),'C_F':str(C),'tau_s':str(tau),'cycle_s':str((S+H)*tau),'rate_Hz':str(1/((S+H)*tau)),'nominal_peak_V':str(Ic*Rsh*3*iv.pi/S),'nominal_drive_peak_abs_A_upper':str(Ic*(beta*12*iv.pi/S**2+3*iv.pi/S+1)),'nominal_drive_heat_J':str(Qheat),'note':'Changed shunt and capacitance, ideal current waveform, not a PDK. Heat excludes controller and bath fluctuations.'},'reference_3J':{'weighted_radius':str(rho),'terminal_energy_interval_over_EJ':str(U),'barrier_over_EJ':str(B),'theta_sufficient_for_drive_tracking_1e-12_from_exact_start':str(theta_needed),'physical_theta':str(theta),'status':'Capture perturbation margin PASS; global tracking bound at physical theta is vacuous, no driven reference BER claim.'}}
# Driven half-flux rf-SQUID memory; ideal current write/read sign, no detector loading.
xlo=I('1.89549426703'); xhi=I('1.89549426704'); assert (xlo-2*iv.sin(xlo)).b<0 and (xhi-2*iv.sin(xhi)).a>0
x=I([xlo.a,xhi.b]); Bmem=1-iv.cos(x)-x*x/4
mu_m=I('.458'); assert mu_m.a>(iv.sqrt(I('2.125'))-1).b
rm=I('.1'); Rm=I('.6'); Sm=I('.5'); Hm=I(10); qm=I('.22'); Vm=4*theta*(iv.exp(2*mu_m*Sm)-1)/(2*mu_m); lm=(1-qm)/(2*Vm)
Pwrite=iv.exp(-lm*Rm**2-I('.5')*iv.ln(qm)+lm*iv.exp(2*mu_m*Sm)*rm**2/qm); Pescape=iv.exp((I('.75')*Rm**2-Bmem)/theta+Hm/beta); Pmem=Pwrite+Pescape; assert Rm.b<x.a and Pmem.b<I('2.570e-11').a
res['memory_write_read']={'x_minimum_interval':str(x),'barrier_over_EJ':str(Bmem),'drive_duration':str(Sm),'initial_weighted_radius':str(rm),'capture_weighted_radius':str(Rm),'read_horizon':str(Hm),'write_tail':str(Pwrite),'sign_escape_tail':str(Pescape),'write_then_ideal_sign_read_failure_upper':str(Pmem),'scope':'One write from prepared left well, ideal sign read at any chosen time in 10-unit idle horizon. No physical readout or repetition/reset certificate.'}
(ROOT/'data/driven_certificate.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
