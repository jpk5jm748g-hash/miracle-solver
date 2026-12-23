"""Check archived R7 outputs and exact certificate comparisons independently."""
import json,math
from fractions import Fraction as F
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
read=lambda n:json.loads((D/(n+'.json')).read_text())
n=read('r7_neutral');p=read('r7_ports');s=read('r7_system');a=read('r7_audit')
assert len(n)==16 and sum(len(x['response']) for x in n)==64
assert max(abs(x['neutrality_error']) for x in n)<2e-9
assert max(abs(x['mu_drop_eV']-.0690795) for x in n)<1e-14
assert max(abs(sum(x['populations'])-2) for x in n)<2e-9
assert max(abs(x['I_balance_A']) for x in n)<1e-15
assert max(abs(x['energy_defect_W']) for x in n)<1e-16
assert max(x['SCBA_defect'] for x in n)<2e-12
assert all(y['converged'] and y['gain_weak_cm']<0 for x in n for y in x['response'])
assert len(p)==27 and all('error' not in x for x in p)
assert all(x['threshold_material_gain_cm']>0 and x['outgoing_defect']<1e-7 and x['outgoing_power_defect']<1e-7 for x in p)
assert all(x['passive']['loss']>=0 and abs(x['passive']['R']+x['passive']['T']+x['passive']['loss']-1)<1e-10 for x in p)
assert len(s)==6
for x in s:
 lo,hi=F(x['lower_exact']),F(x['upper_exact']);assert lo==hi
 assert all(F(q['eta_upper_exact'])<=hi for q in x['candidates'])
 assert max(F(q['eta_mid_exact']) for q in x['candidates'])==lo
 assert x['best_sink_interval']==['250','250']
for x in a['qualification']:
 m,M=x['trials'],x['candidate_count'];assert M*F(99,100)**m<=F(1,20)<M*F(99,100)**(m-1)
print('PASS: 16 neutral states, 64 responses, 27 scalar port roots, 6 exact system optima, 6 sample counts; scope is projected/affine/scalar.')
