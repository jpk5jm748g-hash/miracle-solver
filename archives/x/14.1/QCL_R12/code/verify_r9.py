"""Independent checks on completed archived and R9 output ledgers.
Floating-point numerical tests are not rigorous interval certificates for NEGF or FV.
"""
from pathlib import Path
from fractions import Fraction as F
import math,json
D=Path(__file__).resolve().parents[1]/'data';read=lambda n:json.loads((D/n).read_text())
old=read('r8_response_128_24_0.54.json');assert old['grid']==3841 and len(old['response'])==5 and all(r['converged'] for r in old['response']);assert abs(old['neutrality'])<1e-9
for div in [32,64]:
 p=read(f'r9_response_{div}_0.0005_0.002.json');r=p['rows'];assert len(r)==6 and abs(p['neutrality'])<1e-9 and abs(p['current_balance'])<1e-15
 for name,a in r.items():
  assert a['converged'] and a['residual']<2e-10 and a['continuity_abs']<.008
  f=a['trace_rho'];charges=[sum(z[i] for z in a['lead_charge']) for i in range(2)];assert abs(math.hypot(f[0]-charges[0],f[1]-charges[1])-a['continuity_abs'])<1e-12
 assert r['fixed']['work_gain_cm']<0 and r['weighted']['work_gain_cm']>50
 for a,b in [('fixed','shift_fixed'),('weighted','shift_weighted')]:assert abs(r[a]['work_gain_cm']-r[b]['work_gain_cm'])<.012
 # Check original source-only response agrees with the corresponding archived run.
 q=read(f'r8_response_{div}_24_0.54.json');ref=next(a for a in q['response'] if a['drive']=='full' and abs(a['energy_meV']-16.875)<1e-9);assert abs(ref['gain_cm']-r['fixed']['gain_cm'])<1e-7
x=read('r9_thermal.json');assert len(x)==64
for a,b in zip(x[::2],x[1::2]):
 assert abs(a['peak_K']-b['peak_K'])<.7
 for v in [a,b]:
  assert v['contract']<1 and v['discrete_error_K']<1e-9 and v['balance_W']<1e-9
  assert v['continuous_lower_K']<=v['min_K']<=v['peak_K']<=v['continuous_upper_K'] and v['eta_system']<=v['eta_chip']
assert sum(v['temperature_qualified'] and v['local_current_qualified'] for v in x[1::2])==12
# Rebuild the exact claimed conservative objective from the original archive nodes.
raw=read('r6_midthermal.json');results=read('r9_robust.json');assert len(results)==30
R=F(3588,10**9)/160+F(5,2*10**8)
for v in results:
 if not v['feasible']:continue
 lo=F(v['lower_exact']);hi=F(v['upper_exact']);assert lo==hi==max(F(a['value_exact']) for a in v['candidates']);assert hi==max(F(a['upper_exact']) for a in v['candidates']);f=F(v['shape_exact']);cf=F(v['cop_exact']);s=F(v['best']['sink_exact']);U=F(v['best']['upper_temperature_exact']);assert 275<=s<=300 and U<=400
 rows=[r for r in raw if r['ns_m2']==v['ns'] and 275<=r['T_K']<=400]
 def interp(T,k):
  a,b=next((a,b) for a,b in zip(rows,rows[1:]) if a['T_K']<=T<=b['T_K']);z=(T-a['T_K'])/(b['T_K']-a['T_K']);return F(str(a[k]))*(1-z)+F(str(b[k]))*z
 p=lambda T:interp(T,'Pin_area_Wm2');o=lambda T:interp(T,'Pout_area_Wm2');assert U==s+(1+f)*R*(p(s)-o(s));assert (1+f)*interp(s,'J_kAcm2')<=5
 assert lo==o(U)/(p(U)+(p(U)-o(U))*(300/s-1)/cf)
assert sum(v['feasible'] for v in results)==15
l=read('r9_loss.json');assert len(l['rows'])==27 and l['Nmax']==263
for v in l['rows']:
 assert v['cutoff_TE20_THz']>=l['band_upper_THz']*1.05-1e-12 and v['cutoff_TE01_THz']>=l['band_upper_THz']*1.05-1e-12
 assert abs(v['material_threshold_cm']*(1-v['eta_ext'])-v['material_metal_cm'])<1e-9
for v in read('r9_tolerance.json'):
 if v['feasible']:
  assert v['width_um']>=v['wmin_um'] and v['TE20_over_fmax']>=1.05-1e-12 and v['TE01_over_fmax']>=1.05-1e-12 and v['f_over_TE10']>=1.05-1e-12
  assert v['worst_gain_cm']==max(a['gain_cm'] for a in v['corners'])
print('PASS: 3841-node archived record; 12 new responses; 64 spatial thermal solves; 15 exact rational spatial guarantees; 27 loss and 18 tolerance budgets.')
