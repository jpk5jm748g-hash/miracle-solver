"""Stored R4 data cross-checks; rerun r4_continuous.py for the full interval search."""
import json,math
from fractions import Fraction as F
from r4_thermal_design import D,exact_case
from r4_continuous import choose_length

def load(x):return json.loads((D/(x+'.json')).read_text())
a=load('r4_thermal_design');b=load('r4_continuous');c=load('r4_modes');d=load('r4_pauli');f=load('r4_feedback');bias=load('r4_bias');rr=load('r4_reliability');coll=load('r4_collisions')
assert sum(a['counts'].values())==2112 and len(a['rows'])==a['counts']['ok']==1250
co=[{k:F(v) for k,v in x.items()} for x in a['coefficients']];x=F(b['best']['alpha_out_exact']);l=choose_length(x);best,why=exact_case(b['best']['N'],F(str(b['best']['width_um']))/10**6,l,x,co)
assert why=='ok' and F(best['eta_worst_exact'])==F(b['lower_exact'])
assert max(F(v['eta_worst_exact']) for v in a['rows'])==F(a['best_robust_WPE']['eta_worst_exact'])
assert F(0)<=F(b['upper_exact'])-F(b['lower_exact'])<=F(1,100000) and b['remaining_cells']==0
assert len(bias)==8 and all(v['peak_margin_cm']<0 and v['poisson_defect_V']<2e-7 for v in bias)
assert len(f)==4 and all(abs(v['heat_defect_K'])<1e-6 and v['root']['poisson_defect_V']<2e-8 and v['root']['energy_defect_eV_ps']<1e-10 for v in f)
assert len(c)==2 and all(abs(v['heat_defect_K'])<1e-6 and v['root']['poisson_defect_V']<3e-8 and v['root']['energy_defect_eV_ps']<1e-10 and v['root']['stationary_defect_ps']<1e-10 for v in c)
for v in c:
 r=v['root'];assert r['active_modes']==1 and r['mode_numbers'][r['intensities_ps'].index(max(r['intensities_ps']))]==24 and r['max_inactive_margin_cm']<0 and v['local_residual_slope']>0
 assert abs(r['heat_W']-(r['Pin_W']-r['Pout_W']))<1e-12 and abs(r['WPE']-r['Pout_W']/r['Pin_W'])<1e-12
 assert all(g-l<1e-5 and (s<=1e-8 or abs(g-l)<1e-5) for s,g,l in zip(r['intensities_ps'],r['gain_cm'],r['loss_cm']))
assert len(d)==5 and all(v['stationary_defect_ps']<1e-9 and v['energy_defect_eV_ps']<1e-9 and v['phi_defect_V']<1e-7 and 0<=v['fmax']<1 and v['chosen_inversion']>0 and abs(sum(v['populations'])-1)<1e-12 for v in d)
assert coll['resonant_pair_collisions']==130 and coll['particle_momentum_energy_residuals']==['0']*4
assert all(v['margin_at_1pct_rates_5pct_gain_coeff_10pct_loss']>0 for v in rr['rate_budgets'])
assert 0<rr['cooling']['system_upper_at_worst_chip_WPE']<b['lower']
print('PASS: exact incumbent re-evaluation and grid comparisons; certificate width; bias scan; 4 pair and 2 multimode roots; 5 Pauli cases; two-particle invariants; rate and cooling checks.')
