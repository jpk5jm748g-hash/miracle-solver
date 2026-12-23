"""Outward interval checks for R03. Proofs in manuscript; not a hardware BER.
Independent white shunts; ideal current sources; mpmath.iv enclosure assumed.
"""
import json
from pathlib import Path
from mpmath import iv
iv.dps=48; I=iv.mpf; ROOT=Path(__file__).resolve().parents[1]
h=I('6.62607015e-34'); e=I('1.602176634e-19'); kb=I('1.380649e-23'); T=I('4.2'); alpha=h/(4*iv.pi*e); beta=I('.5'); theta=kb*T/(alpha*I('1e-4'))

def pos(a,b,d):
 assert a.a>0 and d.a>0 and (a*d-b*b).a>0,(a,b,d)

def interval(s):
 a,b=s.strip('[]').split(',');return I([a.strip(),b.strip()])+I(['-1e-35','1e-35'])
# Exact R01 one-shot, two-sided probability enclosure via change of measure.
cert=json.loads((ROOT/'data/interval_certificate.json').read_text()); b=I('.55'); k=I('.4'); p0=iv.atan2(b,iv.sqrt(1-b*b)); q=p0+2*iv.pi
p=[interval(z) for z in cert['final_phase_intervals']]; v=[interval(z) for z in cert['final_velocity_intervals']]; Dp=[p[0]-p[1],2*p[1]-p[0]-p[2],p[2]-p[1]]
grad=[iv.sin(x)-b+k*d for x,d in zip(p,Dp)]; gn=iv.sqrt(sum(z**2 for z in grad)+beta*sum(z**2 for z in v)); B=2*(iv.sqrt(1-b*b)-b*iv.atan2(iv.sqrt(1-b*b),b)); H=interval(cert['energy_over_EJ']); rho=I('.22'); Hplus=H+gn*rho+I('1.1')*rho**2
assert Hplus.b<B.a and all((x-rho).a>(iv.pi-p0).b and (x+rho).b<(3*iv.pi-p0).a for x in p)
# Q OU surrogate: covariance <= theta diag((I+kD)^-1, beta^-1 I), hence chi6 tail.
z=rho**2/(2*theta); qsuccess=1-iv.exp(-z)*(1+z+z*z/2); Dsuccess=I(51)
# Lower bound P(success) from KL binary entropy inequality, with outward arithmetic.
log_success=-(Dsuccess+iv.ln(2))/qsuccess
# Under cancelled trigger, target capture fails unless original-well barrier crossed by s=17.
qfail=1-iv.exp(-B/theta+I(102)); Dfailure=I('1.2')**2*5/(4*theta); log_failure=-(Dfailure+iv.ln(2))/qfail
assert qsuccess.a>I('.9998').a and qfail.a>I('.999').a
out={'R01_original':{'weighted_capture_radius':str(rho),'enlarged_energy_upper':str(Hplus.b),'barrier':str(B),'OU_success_lower':str(qsuccess.a),'KL_success_upper':str(Dsuccess),'log10_success_lower':str((log_success/iv.ln(10)).a),'log10_failure_lower':str((log_failure/iv.ln(10)).a),'scope':'Exact classical SDE, exact nominal initialization, terminal capture test at 17. Both tails bounded away from zero but weak; no high-reliability or repeat claim.'}}
# New staggered, individually driven 3JJ ideal network at zero bias.
Ic=I('.002'); th=kb*T/(alpha*Ic); S=I('.5'); r=I('.4'); R=I('1.15'); D=I('2.4'); Htime=I(220); g=I('.1'); ell=I('.25'); c=I('.025'); lo=I('.35'); hi=I('1.21'); m=iv.sin(D)/D; u=(1-iv.cos(D))/D**2; w12=g/iv.sqrt(2); W11=I('1.1')+g
pos(u+g-lo,w12,I('.5')-lo);pos(hi-W11,-w12,hi-I('.5'))
pos(2*g*m-ell*(2*g)**2-c*W11,-ell*2*g*iv.sqrt(2)-c*w12,2*(1-2*g)-2*ell-c*I('.5'))
assert R.b<D.a<iv.pi.a
mu=I('.733'); assert mu.a>(iv.sqrt(3)-1).b; V=4*th*(iv.exp(2*mu*S)-1)/(2*mu); qdrive=I('.5'); lam=(1-qdrive)/(2*V)
logs=[-lam*R**2-I('1.5')*iv.ln(qdrive)+lam*iv.exp(2*mu*S)*r*r/qdrive,(I('1.1')*R**2-(1-iv.cos(D)))/th+6*Htime,-ell*lo*r*r/th+ell*hi*R**2*iv.exp(-c*Htime)/th+6*ell/c*(1-iv.exp(-c*Htime))]; terms=[iv.exp(x) for x in logs]; total=sum(terms,I(0));assert total.b<I('1e-30').a,total
Rsh=I('.025'); tau=alpha/(Ic*Rsh); dur=I('.4'); EJ=alpha*Ic; heat=3*EJ*24*iv.pi**2/(5*dur); peakV=Ic*Rsh*3*iv.pi/dur; peakI=Ic*(beta*12*iv.pi/dur**2+3*iv.pi/dur+1+I('.4')*4*iv.pi)
out['staggered_network']={'theta':str(th),'N':3,'S':str(S),'pulse_duration':str(dur),'start_offsets':['0','.05','.1'],'idle':str(Htime),'reset_r':str(r),'capture_R':str(R),'phase_limit':str(D),'lo':str(lo),'hi':str(hi),'g':str(g),'ell':str(ell),'c':str(c),'probability_terms':[str(z) for z in terms],'sum_upper':str(total.b),'Ic_A':str(Ic),'R_ohm':str(Rsh),'C_F':str(beta*alpha/(Ic*Rsh**2)),'L_H':str(alpha/(Ic*I('.4'))),'nominal_peak_V':str(peakV),'peak_abs_current_upper_A':str(peakI),'nominal_heat_J':str(heat),'repetition_rate_Hz':str(1/((S+Htime)*tau)),'scope':'Uniform cycle bound in individually clock-driven ideal 3JJ inductive network; no causal one-port transmission, fabricated design or quantum reliability.'}
# Sharp pulse energy with dimensionless v=V/(Ic R), s=t/tau. v'=A at ramp.
A=I(2); duration=I(5); area=2*iv.pi; cap=I('2.5'); plateau=(A*duration-iv.sqrt((A*duration)**2-4*A*area))/2; assert plateau.b<cap.a and (2*plateau/A).b<duration.a
integ=plateau**2*duration-4*plateau**3/(3*A); EI=alpha*I('1e-4'); lower=EI*integ; cubic=EI*24*iv.pi**2/(5*duration); min_time=area/cap+cap/A;assert (area-cap**2/A).a>0
out['slew_optimum']={'v_plateau':str(plateau),'physical_voltage_V':str(plateau*I('5e-4')),'duration_s':str(duration*alpha/I('5e-4')),'min_feasible_duration_s':str(min_time*alpha/I('5e-4')),'sharp_heat_J':str(lower),'cubic_heat_J':str(cubic),'reduction_fraction_vs_cubic':str(1-lower/cubic),'current_upper_A':str(I('1e-4')*(beta*A+plateau+1)),'scope':'Exact minimum ideal shunt heat for specified fixed duration, flux, voltage/slew bounds, rest endpoints; reversible ideal current source, no controller energy.'}
# Quantum charge cutoff finite-range hopping, L=5. Tail bound uses factorial + geometric ratio.
L=I(5); d=35; fac=1
for j in range(1,d+1):fac*=j
err=2*L**d/fac/(1-L/(d+1));assert err.b<I('1e-14').a
p2=iv.sin(iv.sqrt(2)*iv.pi)**2/2
out['quantum']={'integrated_hopping_norm':str(L),'first_differing_order':d,'vector_norm_error_upper':str(err.b),'same_two_point_example_failure_A':'0','same_two_point_example_failure_B':str(p2),'scope':'Finite hopping compact-rotor class with sector-preserving block dynamics, support initial charge; not quantum BER of R01.'}
(ROOT/'data/r03_certificate.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
