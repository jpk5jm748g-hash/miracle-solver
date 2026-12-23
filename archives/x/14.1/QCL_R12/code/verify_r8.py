"""Independent archive checks, including rational endpoint/critical-point validation.
Does not establish continuum transport convergence or measured device performance.
"""
import json, math
from fractions import Fraction as F
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
read=lambda n:json.loads((D/n).read_text())
files=sorted(D.glob('r8_response_*.json'));n=[read(p.name) for p in files];assert {v['div'] for v in n}>={32,64}
for x in n:
 assert abs(x['neutrality'])<2e-9 and x['stationary_defect']<2e-12 and abs(x['current_balance'])<1e-15
 for e in set(y['energy_meV'] for y in x['response']):
  z=[y for y in x['response'] if y['energy_meV']==e]; assert len(z)==5 and all(y['converged'] for y in z)
  g=next(y for y in z if y['drive']=='uniform_covariant');u=next(y for y in z if y['drive']=='uniform_fixed_leads')
  assert g['gauge_rel_gn']<1e-5 and abs(g['gain_cm'])<.001 and abs(g['gain_cm'])<abs(u['gain_cm'])*1e-4
r=read('r8_robust.json');assert len(r)==36
for a in r:
 if a['feasible']:
  lo,hi=F(a['lower_exact']),F(a['upper_exact']); assert lo==hi and 0<lo<1
  assert max(F(c['value_exact']) for c in a['candidates'])==lo and max(F(c['upper_exact']) for c in a['candidates'])==hi
  s=F(a['best']['sink_exact']);assert F(a['sink_interval_exact'][0])<=s<=F(a['sink_interval_exact'][1])
  T=F(a['best']['T_worst_exact']); assert F(a['T_interval_exact'][0])<=T<=F(a['T_interval_exact'][1])
  # reconstruct the original interpolant at the claimed exact worst equilibrium
  raw=read('r6_midthermal.json');raw=[v for v in raw if v['ns_m2']==a['ns']];i=next(i for i in range(len(raw)-1) if F(raw[i]['T_K'])<=T<=F(raw[i+1]['T_K']))
  f=(T-F(raw[i]['T_K']))/25; q=lambda k:F(str(raw[i][k]))*(1-f)+F(str(raw[i+1][k]))*f
  d=F(a['error_exact']);p=q('Pin_area_Wm2')*(1+d);o=q('Pout_area_Wm2')*(1-d);h=p-o
  assert T-s==F(5,10**8)*h and (1+d)*q('J_kAcm2')<=5 and (1-d)*q('darkgain_cm')-(1+d)*q('loss_cm')>=F(1,10)
  assert o/(p+h*(300/s-1)/F(a['cop_exact']))==lo
z=read('r8_spatial.json');assert len(z['thermal'])==36 and len(z['vector'])==9
for a in z['thermal']:
 assert a['hotspot_penalty_K']>=0 and a['spatial_peak_rise_K']>=a['uniform_peak_rise_K']>=a['mean_rise_K']
 assert a['boundary_balance_W']<1e-12 and a['quadrature_balance_W']<1e-12
for a in z['vector']:assert abs(a['total_cm']-a['top_bottom_cm']-a['sidewall_cm'])<1e-10 and 0<a['sidewall_fraction']<1
for a in z['gaussian_yield']:
 assert abs(a['coordinates']*math.erfc(a['delta']/(math.sqrt(2)*a['required_marginal_sigma_max']))-.01)<1e-12
print('PASS:',len(n),'NEGF grids,',sum(len(x['response']) for x in n),'response tests,',sum(x['feasible'] for x in r),'exact robust optima, 36 spatial cases, 9 conductor budgets, 8 Gaussian targets.')
