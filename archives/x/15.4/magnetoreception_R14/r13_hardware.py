"""R13 engineering reference. Finite-bandwidth linear loop, bounded thermal model,
RF parasitics, optical TIA and exact lead/field budget. No vendor SPICE or measured hardware.
All tolerances are chosen acceptance envelopes, not supplier guarantees.
"""
from fractions import Fraction as F
import json, math, itertools, csv
import numpy as np
from scipy import signal
from scipy.constants import mu_0,k,h,c,e,physical_constants
from scipy.special import ellipk,ellipe
from pathlib import Path
from r13_field import rnd,add,mul,sub,sqrt,e as ex
R12=json.load(open('r12_design_results.json')); FIELD=json.load(open('r13_field.json')); MATCH=json.load(open('r13_matching.json'))
# Geometric design defined before tests. D is minimum separation to ALL swept points and connectors.
D=F(1,4);sample=F(1,100);I=F(1,2);L_pair=F(2);delta=F(65,100000);L_unpaired=F(3,10)
# Analytic derivative norm for Coulomb kernel of order m: (m+1)!/D^(m+2).
# Current distribution is odd under spatial inversion; B is even; compare to center.
# Paired translated legs have D^2 field <= (mu0/4pi) I L_pair delta 4!/D^5.
# Unpaired remainder (incl. cut arcs and bridges) uses 3!/D^4.
# 1.000001e-7 upper bound for mu0/4pi (SI is measured, not exact post-2019).
mu4=F(1000001,10**13)
lead_pair=mu4*I*L_pair*delta*24*sample**2/(2*D**5)*10**9
lead_un=mu4*I*L_unpaired*6*sample**2/(2*D**4)*10**9
lead=3*(lead_pair+lead_un)
# Bound on assumed qualification residuals, not demonstrated component accuracy.
geom=F(*MATCH[2]['upper_exact']);budget={'winding_and_axis_tilt':float(geom),'ideal_mirrored_leads_and_junctions':float(lead),'absolute_center_residual_includes_current_errors':1.5,'ambient_spatial_residual':.5,'frame_and_finite_wire_residual':.5,'harness_mirror_mismatch_residual':.5}
B=sum([geom,lead,F(3,2),F(1,2),F(1,2),F(1,2)]);assert B<F(8)
# R7 reduced proxy bound for the new budget. This does not certify full-model contrast.
L=F(252,1000);p=json.load(open('r7_dual.json'));contrast=-F(*p['contrast_center_exact'])-F(*p['contrast_radius_exact']);lower=contrast-2*L*B/1000;assert lower>0
# Exact inequalities for linear loop: quartic Routh-Hurwitz. Independent interval endpoints.
# Controller R_in=10k, series R_f+C_f. Power voltage follower and sense LPF have poles.
Rin=10000;RF=[39000,45300,49900];CF=[27e-9,24e-9,22e-9];taua=(F(2,10**6),F(20,10**6));taus=(F(5,10**6),F(40,10**6));
rows=[];corners=[];ramp=[];Rth=4;Tamb=30;Icap=.52;alpha=.00393;Imax=.5;Vrail=27;Rho=1.724e-8;shunt=1
for j,v in enumerate(R12['electrical']):
 rc=(v['length_m']-4)*Rho/(2*np.pi*.0005**2/4);rl=4*Rho/(np.pi*.0005**2/4)
 # Worst 5% resistance, 30 C ambient, bounded Rth 4 K/W, trip current <=.52 A.
 def temperature(i):
  p=Rth*i*i*rc*1.05;return Tamb+p*(1+alpha*(Tamb-20))/(1-p*alpha)
 hot=temperature(Icap); assert hot<55
 rhi=(2*rc*1.05*(1+alpha*(hot-20))+rl*1.05*(1+alpha*(Tamb-20)))+1.005
 rlo=v['resistance_20C_ohm']*.95+.995
 # round intervals outwards to milli-ohm and microhenry
 R=(F(math.floor(rlo*1000),1000),F(math.ceil(rhi*1000),1000));L0=v['L_H'];LL=(F(math.floor(.7*L0*10**6),10**6),F(math.ceil(1.3*L0*10**6),10**6));kp=F(RF[j],Rin);ki=1/(F(Rin)*F(str(CF[j])));KP=(kp*F(98,100),kp*F(102,100));KI=(ki*F(98,100),ki*F(102,100))
 # exact interval arithmetic, all endpoints positive
 ss=add(taua,taus);tt=mul(taua,taus);a4=mul(LL,tt);a3=add(mul(LL,ss),mul(R,tt));a2=add(LL,mul(R,ss));a1=add(R,KP);a0=KI;d2=sub(mul(a3,a2),mul(a4,a1));d3=sub(mul(d2,a1),mul(mul(a3,a3),a0));assert d2[0]>0 and d3[0]>0
 # DC coil current max and slew demand; use separate worst-case hot voltage and 0.5 A/s.
 demand=float(R[1])*Imax+float(LL[1])*.5;assert demand<22
 Vsupmax=27.54;pd=Vsupmax**2/(4*float(R[0]))+2*Vsupmax*.025;Tj=Tamb+8*pd;assert Tj<125
 # All 64 vertex cases for the linear, unsaturated four-state loop.
 # x=(i, integrator command voltage, actuator voltage, measured current)
 max_real=-1e10;min_pm=180;max_settle=0;max_tracking=0
 for rv,lv,ka,ki0,ta,ts in itertools.product(R,LL,KP,KI,taua,taus):
  rv,lv,ka,ki0,ta,ts=map(float,[rv,lv,ka,ki0,ta,ts]);A=np.array([[-rv/lv,0,1/lv,0],[0,0,0,-ki0],[0,1/ta,-1/ta,-ka/ta],[1/ts,0,0,-1/ts]]);bv=np.array([0,ki0,ka/ta,0]);eig=np.linalg.eigvals(A);re=max(eig.real);assert re<0;max_real=max(max_real,re)
  # dense log frequency evaluation: numerical margin, not continuum proof.
  f=np.logspace(-1,6,3000);s=2j*np.pi*f;ol=(ka+ki0/s)/((rv+lv*s)*(1+s*ta)*(1+s*ts));idx=np.flatnonzero(np.abs(ol)<=1);ix=idx[0];phase=np.angle(ol[ix],deg=True);pm=180+phase;min_pm=min(min_pm,pm)
  # exact model steady ramp lag = R/Ki * slew; after stop transient tracked numerically.
  lag=rv/ki0*.5;max_tracking=max(max_tracking,lag)
  # analytic step response via state transition, sampled after 0.25 s.
  from scipy.linalg import expm
  xss=-np.linalg.solve(A,bv);err=abs((expm(A*.25)@xss)[0]);max_settle=max(max_settle,err)
  corners.append(dict(axis='XYZ'[j],R=rv,L=lv,Kp=ka,Ki=ki0,tau_a=ta,tau_s=ts,max_pole_real_s_1=re,phase_margin_grid_deg=pm,relative_step_error_at_250ms=err))
 # saturated voltage + slew simulation, representative hot/cold and +/- reversal.
 # Exact discretization of first-order sense and actuator, Euler coil/integrator at 2 us.
 # To avoid millions of slow Python loops, use scipy LSODA with piecewise target and continuous saturation.
 from scipy.integrate import solve_ivp
 for rv,lv,sg in itertools.product([float(R[0]),float(R[1])],[float(LL[0]),float(LL[1])],[-1,1]):
  kp0=float(kp);ki0=float(ki);ta=float(taua[1]);ts=float(taus[1]);i0=-sg*.5;T=2.;
  def target(t):return sg*min(.5,-.5+.5*t)
  def fun(t,x):
   i,z,u,y=x;er=target(t)-y;raw=kp0*er+z;v=np.clip(raw,-22,22);return [(u-rv*i)/lv,ki0*er+200*(v-raw),(v-u)/ta,(i-y)/ts]
  sol=solve_ivp(fun,(0,T+.25),[i0,rv*i0,rv*i0,i0],method='LSODA',rtol=1e-9,atol=1e-11,t_eval=np.linspace(0,T+.25,2251));assert sol.success
  ramp.append(dict(axis='XYZ'[j],R=rv,L=lv,direction=sg,max_current_A=float(np.max(abs(sol.y[0]))),max_actuator_V=float(np.max(abs(sol.y[2]))),endpoint_error_A=float(abs(sol.y[0,-1]-sg*.5))))
 rows.append(dict(axis='XYZ'[j],R_range_ohm=list(map(float,R)),L_range_H=list(map(float,LL)),Kp=float(kp),Ki=float(ki),Rf_ohm=RF[j],Cf_F=CF[j],Routh_delta2_lower=float(d2[0]),Routh_delta3_lower=float(d3[0]),worst_Tmean_0p5A_C=temperature(.5),worst_Tmean_0p52A_C=hot,voltage_demand_upper_V=demand,amplifier_dissipation_upper_W=pd,Tj_lumped_upper_C=Tj,max_pole_real_s_1=max_real,min_sampled_phase_margin_deg=min_pm,max_relative_step_error_at_250ms=max_settle,max_steady_ramp_lag_A=max_tracking))
# RF lumped two-loop network. Full coil distributed resonances are not represented.
rfr=.06;wire=.0005;m=4*rfr*rfr/(4*rfr*rfr+rfr*rfr);mut=mu_0*rfr*((2-m)*ellipk(m)-2*ellipe(m))/np.sqrt(m);Lrf=2*(mu_0*rfr*(math.log(8*rfr/(wire/2))-1.75)+mut);grf=R12['RF']['gain_T_A'];irf=100e-9/grf;rf=[]
for f,ll,cap,rr,m12,rd,ld,cd,rout in itertools.product([.7e6,1.40125e6,2.8e6],[.7*Lrf,1.3*Lrf],[0,100e-12],[.07,.3],[0,10e-6],[25,43],[.021,.053],[0,100e-12],[.1,100]):
 s=2j*np.pi*f;zd=rd+s*ld;ze=1/(1/rout+s*cd);zrf=rr+s*ll-(s*m12)**2/(zd+ze);den=zrf+1050*(1+s*cap*zrf);vs=irf*abs(den);dc_ratio=abs(s*m12/(zd+ze))*max(R12['gains_T_A'])/grf;rf.append(dict(f_Hz=f,Lrf_H=ll,Cp_F=cap,Rrf_ohm=rr,M_H=m12,Rdc_ohm=rd,Ldc_H=ld,Cdc_F=cd,driver_R_ohm=rout,source_peak_V=vs,secondary_field_ratio=dc_ratio))
# TIA finite amplifier single-pole model with one additional parasitic pole.
# ideal noise gain NG=(1+s Rf(Cf+Cin))/(1+s Rf Cf); open loop A=omega_t/(s*(1+s*tau2)).
# characteristic s(1+s*tau2)(1+s Rf(Cf+Cin))+omega_t(1+s Rf Cf).
# candidate amplifier ADA4530-1 GBW nominal 2 MHz; 0.5..3 MHz design envelope.
opt=[];Rf=10e6;Cf=15.9e-12
for cin,gbw,f2,cft,rt in itertools.product([5e-12,100e-12],[.5e6,3e6],[.5e6,5e6],[.95*Cf,1.05*Cf],[.99*Rf,1.01*Rf]):
 wt=2*np.pi*gbw;tau2=1/(2*np.pi*f2);A=rt*(cft+cin);B0=rt*cft;poly=[tau2*A,A+tau2,1+wt*B0,wt];roots=np.roots(poly);assert max(roots.real)<0;f=np.logspace(0,8,5000);s=2j*np.pi*f;ol=wt/(s*(1+s*tau2))*(1+s*B0)/(1+s*A);ix=np.flatnonzero(abs(ol)<=1)[0];opt.append(dict(Cin_F=cin,GBW_Hz=gbw,second_pole_Hz=f2,Cf_F=cft,Rf_ohm=rt,max_pole_real_s_1=float(max(roots.real)),phase_margin_grid_deg=float(180+np.angle(ol[ix],deg=True))))
# 100 MHz resonance is separate from the geomagnetic test.
zeeman_per_T=physical_constants['electron gyromag. ratio in MHz/T'][0] if 'electron gyromag. ratio in MHz/T' in physical_constants else 28024.95164
# physical_constants entry is MHz/T (not rad/s/T); use 28.02495164 GHz/T scale.
B100=100/28024.95164
# Freeze traceable coil turn geometry: one row per circular centerline.
with open('r13_winding_centers.csv','w') as file:
 w=csv.writer(file);w.writerow(['axis','coil_sign','radial_index','axial_index','radius_m','axial_center_m']);
 for j,(r,sp) in enumerate(zip([.25,.28,.31],FIELD['tuned_spacing_m'])):
  for sg,u,v in itertools.product([-1,1],range(10),range(10)):w.writerow(['XYZ'[j],sg,u,v,format(r+(u-4.5)*.00065,'.9f'),format(sg*(sp/2+(v-4.5)*.00065),'.9f')])
for name,rs in [('r13_loop_corners.csv',corners),('r13_ramp_cases.csv',ramp),('r13_rf_corners.csv',rf),('r13_tia_corners.csv',opt)]:
 with open(name,'w') as fo:w=csv.DictWriter(fo,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
out=dict(lead_pair_nT_axis=float(lead_pair),lead_unpaired_nT_axis=float(lead_un),lead_total_nT=float(lead),field_budget_nT=budget,budget_total_nT=float(B),budget_exact=[B.numerator,B.denominator],proxy_lower=float(lower),rows=rows,loop_corners=len(corners),ramp_cases=len(ramp),ramp_max_voltage_V=max(a['max_actuator_V'] for a in ramp),ramp_max_current_A=max(a['max_current_A'] for a in ramp),ramp_max_endpoint_error_A=max(a['endpoint_error_A'] for a in ramp),RF=dict(cases=len(rf),L_nom_H=Lrf,max_source_peak_V=max(a['source_peak_V'] for a in rf),max_secondary_field_ratio=max(a['secondary_field_ratio'] for a in rf),ideal_current_A=irf),TIA=dict(cases=len(opt),min_grid_margin_deg=min(a['phase_margin_grid_deg'] for a in opt),max_pole_real_s_1=max(a['max_pole_real_s_1'] for a in opt)),B100MHz_T=B100,status='exact lead/field budget conditional on routing and acceptance; exact Routh interval for declared circuit model; numerical lumped thermal/RF/optical simulations; no vendor SPICE or manufacture')
Path('r13_hardware.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
