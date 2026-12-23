#!/usr/bin/env python3
"""Selected matched higher order terms; exact NR 2S-2P Uehling expectation; fixed-input finite-size bound."""
import mpmath as m, json
from pathlib import Path
from math import comb
m.mp.dps=65
M=m.mpf; alpha=M('0.0072973525643'); mu=M('1836.152673426')/(1+M('1836.152673426')); g=alpha; a=mu*g
mc=2*M('3289841960250000')/alpha**2; pref=alpha*g**4*mc*mu**3/(8*m.pi); L=m.log(1/(mu*g*g))
b=json.loads(Path('bethe_results.json').read_text()); k2=sum(map(M,b[1]['bethe_log_interval']))/2; k1=sum(map(M,b[0]['bethe_log_interval']))/2
kP=sum(map(M,b[2]['bethe_log_interval']))/2; R=M('.8406'); me=mc*M('6.62607015e-34')/M('1.602176634e-19'); rr=R*me/M('197326980.4')
fs=M(2)/3*g**4*mc*mu**3*rr**2/8
se0=pref*(M(4)/3*(L-k2+kP)+M(10)/9+1/(6*mu))
vp0=-M(4)/15*pref; se50=pref*g*m.pi*(M(139)/32-2*m.log(2)); vp50=pref*g*5*m.pi/48
se62=pref*g*g*(-L**2); se61=pref*g*g*((M(67)/30+M(16)/3*m.log(2)-M(103)/180)*L)
seG=pref*g*g*(M('-31.185150')-M('-.97350')) # CODATA 2018 table IV reference values
vp61=-M(2)/15*pref*g*g*L
wk=pref*g*g*(M(19)/45-m.pi**2/27+(M(1)/16-M(31)*m.pi**2/2880)*m.pi*g)
B40S=3*m.pi**2/2*m.log(2)-10*m.pi**2/27-M(2179)/648-M(9)/4*m.zeta(3)
B40P=(m.pi**2/2*m.log(2)-m.pi**2/12-M(197)/144-3*m.zeta(3)/4)/(3*mu)
p2=pref*alpha/m.pi
B40=p2*(B40S-B40P); B50=p2*g*M('-21.55447');B63=-p2*g*g*M(8)/27*L**3
B62=p2*g*g*L**2*(M(16)/9*(M(71)/60-2*m.log(2)+1-M(1)/2+M(1)/16)-M(1)/9)
# Exact expectation of one-loop Uehling in nonrelativistic 2S-2P; not added to matched VP expansion.
C=-alpha*g*a**3*mc/(12*m.pi)
f=lambda x: m.sqrt(1-x*x)*(1+x*x/2)*x/(1+a*x/2)**4
u=C*m.quad(f,[0,1]); mom=lambda k:m.beta(M(k+2)/2,M(3)/2)/2+m.beta(M(k+4)/2,M(3)/2)/4
N=12; part=C*sum((-1)**k*comb(k+3,3)*(a/2)**k*mom(k) for k in range(N)); tail=abs(C)*comb(N+3,3)*(a/2)**N*mom(N)
assert abs(part-u)<tail
# uniform sphere rms radius R: <r^3>=(1/2) (sqrt(5/3)R)^3; 1S first-order contact difference <= a * <r^3>/<r^2> times leading.
fs1=8*fs; sphere_err=fs1*a*M(1)/2*(m.sqrt(M(5)/3)*rr)**3/rr**2
terms={'SE_selected_R01':se0+se50,'VP_selected_R01':vp0+vp50,'finite_size_2S_leading':fs,'SE_A62':se62,'SE_A61':se61,'SE_GSE_imported':seG,'VP_V61':vp61,'WK_selected':wk,'two_loop_B40':B40,'two_loop_B50':B50,'two_loop_B63':B63,'two_loop_B62':B62}
val=sum(terms.values()); out={'selected_terms_Hz':{k:m.nstr(v,25) for k,v in terms.items()},'selected_sum_MHz':m.nstr(val/1e6,20),'reference_minus_selected_Hz':m.nstr(M('1057.8298')*1e6-val,20),'Uehling_NR_2S_2P_Hz':m.nstr(u,25),'Uehling_NR_12term_analytic_tail_Hz':m.nstr(tail,15),'Uehling_NR_minus_R01_V40_V50_Hz':m.nstr(u-(vp0+vp50),20),'1S_uniform_sphere_first_order_size_contact_error_upper_Hz':m.nstr(sphere_err,20),'Bethe_2S_interval_contribution_width_Hz':m.nstr(pref*M(4)/3*(M(b[1]['bethe_log_interval'][1])-M(b[1]['bethe_log_interval'][0])),20),'scope':'selected terms only; GSE and B coefficients imported; GVP constant, B61/B60, higher radiative terms, recoil, polarizability, input error omitted; exact analytic Uehling tail within NR model; finite size error only first-order uniform sphere model.'}
Path('hydrogen_r02_results.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
