"""Interval verification of a thermal Gaussian pointer, classical boundary-kick composition,
and fixed-shape capacitance/current/heat budgeting. No quantum-to-classical identification.
"""
from mpmath import iv
from pathlib import Path
import json
iv.dps=45; I=iv.mpf
root=Path(__file__).resolve().parents[1]; j=json.loads((root/'data/r08_receiver_certificate.json').read_text())
def enclosure(s):return I([x.strip() for x in s.strip('[]').split(',')])
h=I('6.62607015e-34');hb=h/(2*iv.pi);a=hb/(2*I('1.602176634e-19'));kb=I('1.380649e-23');T=I('4.2');ic=I('.0017');H=I(20);beta=I('.5');M=I(160);w=I('1.5')*8*kb*T/(a*ic)*I('1.01');g=w/I('1.5')
r=j['results'][1];A=enclosure(r['A_final']);K=enclosure(r['K_upper']);d_over_g=enclosure(r['d_over_g']);eps=enclosure(j['nominal_return_Qnorm']);vm=I('28.996');assert vm.a>enclosure(j['vmax_upper']).b
vc=I('.00006897');assert (vc*vm).b<I('.002').a
C=beta*a*ic/vc**2;R=vc/ic;L=a/(3*ic);f=vc/(a*H)
# Harmonic pointer prepared at thermal equilibrium. Exact free return over 10 clock harmonics.
fp=10*f;omega=2*iv.pi*fp;ct=1/iv.tanh(hb*omega/(2*kb*T)) if hasattr(iv,'tanh') else (iv.exp(hb*omega/(kb*T))+1)/(iv.exp(hb*omega/(kb*T))-1)
sigma=I('.2');Z=2*(a*sigma)**2/(hb*ct);Cp=1/(omega*Z);Lp=Z/omega;sigQ=iv.sqrt(hb*ct/(2*Z));sv=sigQ/(C*vc);qkick=iv.sqrt(beta)*9*sv
# Meter kick at prior cycle end + meter kick at current cycle start. Pointer charge is shared
# across its own two pulses; no independence between those pulses is invoked.
shift=eps+2*qkick;pkick=(2*iv.exp(-I('81')/2)).b
# For the nominal post-kick preparation (before any evolution) moment <= M.
assert iv.exp(qkick**2/w).b<M.a
ret_candidates=[]
for dt in ['.01','.02','.03','.04','.05','.06','.07','.08']:
 delta=I(dt);den=1-(1+delta)*g*K/w
 if den.a<=0:continue
 frac=((1+delta)*iv.exp(A)/den).b
 if frac>=1:continue
 ret=iv.exp((1+1/delta)*shift**2/w-d_over_g*iv.ln(den)+frac*iv.ln(M)).b
 ret_candidates.append((ret,dt,den,frac))
ret,delta,den,frac=min(ret_candidates,key=lambda v:v[0]);assert ret.b<M.a
# M changes from 80 to 160, multiplies window bound by at most 2 (s<=1).
# A charge-tail failure can be assigned once per cycle, and once at initial preparation
# if indexing begins before the initial meter. Readout tail retained from source certificate.
pbound=(2*enclosure(r['tube_first_failure_upper'])+enclosure(r['readout_upper'])+pkick).b
assert pbound<I('1e-16').a
# Exact mean kinetic-energy addition for a single ideal kick with independent centered meter.
Eback=sigQ**2/(2*C);Qnom=enclosure(j['design']['heat_J']);period=1/f
# Safe successful terminal meter impulses: individual |v| near equilibrium <= nominal eps plus .3*sqrt(2+86/255)
v_boundary=(I('.3')*iv.sqrt(2+I(86)/255)+eps*iv.sqrt(2+I(86)/255)+9*sv).b
# Deterministic cap/area/current scenario, not a complete device ledger. Only external capacitors counted.
# WRspice SFQ5ee example default C_j/Ic=0.7 pF/mA, not a process upper bound.
cpic=I('.7e-9');Cint=cpic*ic;Cext=C-Cint;assert Cext.a>0
N=1637;S=I('5e11');area=I('30e6');lanes=int(float((S/f).b))+1;assert ((lanes-1)*f).b<S.a and (lanes*f).a>S.b
# Nominal R07 selected scaling point, conservative display decimals for comparison only.
# Use exact interval quantities from its certificate.
old=json.loads((root/'data/r07_scaling_frontier.json').read_text())['selected_10pct_budget_upper_endpoint'];oldic=enclosure(old['Ic_A']);oldf=enclosure(old['f_Hz']);oldc=enclosure(old['C_per_node_F']);oldext=oldc-cpic*oldic
oldlanes=int(float((S/oldf).b))+1;assert ((oldlanes-1)*oldf).b<S.a and (oldlanes*oldf).a>S.b
# Bound for intrinsic-only C if certified peak voltage envelope is to be honored.
vcmin=iv.sqrt(beta*a/cpic);ratio= C/(cpic*ic);vcmax=I('.002')/vm;assert vcmin.a>vcmax.b
# Integer capacity of external capacitor-only area under fixed point.
rows=[]
for dens in [1,10,50,100,250,500,1000]:
 density=I(dens)*I('1e-15');vals=[]
 for n,cap,clock in [(3,oldext,oldf),(4,Cext,f)]:
  exact=area*density/(N*n*cap);lo=int(float(exact.a));hi=int(float(exact.b));assert lo==hi
  assert I(lo).b<=exact.a and exact.b<I(lo+1).a
  vals.append({'lanes_upper_under_model':lo,'throughput_Hz':str(lo*clock)})
 rows.append({'density_fF_um2':dens,'R07':vals[0],'R08':vals[1]})
req8=lanes*N*4*Cext/area;req7=oldlanes*N*3*oldext/area
# Sum of ideal source port currents, not room-temperature input current.
Qtrig=55*ic*I('.48')*a/vc;avg_trigger=S*N*Qtrig;nom_cold=S*N*Qnom
out={'scope':'Exact ideal quantum single-kick meter identity, classical Gaussian two-kick echo contract only. No physical quantum BER or detector realization; fixed-shape cap area scenario.',
 'design':{'Vc_V':str(vc),'C_F':str(C),'R_ohm':str(R),'L_H':str(L),'f_Hz':str(f),'cycle_s':str(period),'Vpeak_upper_V':str(vc*vm),'input_peak_A':str((I(55)+I('.014'))*ic),'nominal_active_heat_J':str(Qnom)},
 'meter':{'frequency_Hz':str(fp),'harmonic_index':10,'coth':str(ct),'Z_ohm':str(Z),'C_F':str(Cp),'L_H':str(Lp),'phase_sigma_rad':str(sigma),'charge_sigma_C':str(sigQ),'normalized_velocity_sigma':str(sv),'single_kick_mean_energy_J':str(Eback),'kick_9sigma_Qnorm':str(qkick),'charge_tail_upper':str(pkick),'moment_M':160,'delta':delta,'returned_moment_upper':str(ret),'D0_lower':str(den.a),'initial_exponent_fraction':str(frac),'initial_moment_upper':str(iv.exp(qkick**2/w).b),'terminal_velocity_bound_after_kick':str(v_boundary),'cycle_first_failure_upper':str(pbound),'first_prep_tail_accounting':'charge tail assigned once per meter, including the initial meter; (m+1)*bound is conservative for m cycles'},
 'system':{'module_count_per_lane_scenario':N,'target_throughput_Hz':str(S),'area_um2':str(area),'intrinsic_cpic_F_per_A_example':str(cpic),'R08_Cintrinsic_F':str(Cint),'R08_Cexternal_F':str(Cext),'R08_total_to_intrinsic_ratio':str(ratio),'intrinsic_only_min_Vc_V':str(vcmin),'certified_peak_limit_max_Vc_V':str(vcmax),'R08_lanes':lanes,'R07_lanes':oldlanes,'R08_required_external_density_F_um2':str(req8),'R07_required_external_density_F_um2':str(req7),'R08_full_activity_nominal_cold_W':str(nom_cold),'R08_trigger_charge_C':str(Qtrig),'R08_average_sum_trigger_port_current_A':str(avg_trigger),'R08_1637_module_first_failure_bound':str(N*pbound),'rated_12500W_at_target_J_op':str(I(12500)/S),'capacitor_only_scenarios':rows}}
(root/'data/r08_meter_system.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
