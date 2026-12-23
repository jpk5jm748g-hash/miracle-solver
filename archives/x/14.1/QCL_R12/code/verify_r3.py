"""Verify stored numerical and exact rationalized R3 outputs; no physical validation claim."""
import json
from fractions import Fraction
from pathlib import Path
D=Path(__file__).resolve().parents[1]/'data'
def read(s):return json.loads((D/s).read_text())
a=read('r3_transport.json');b=read('r3_negf.json');c=read('r3_opt.json');d=read('r3_thermal.json');f=read('r3_coupled.json')
assert len(a)==13 and all(x['poisson_defect_V']<2e-7 and x['stationary_res_ps']<1e-10 and x['energy_res_eV_ps']<1e-10 and x['p_min']>=0 and abs(x['p_sum']-1)<1e-12 for x in a)
assert len(b)==4 and all(x['residual']<2e-10 and min(x['rho_eig']+x['hole_eig'])>=0 and abs(x['I_ph_A'])<2e-24 and abs(x['I_balance_A'])<5e-16 and abs(x['energy_balance_W'])<5e-17 for x in b)
assert len(c)==16 and all(Fraction(x['lower_exact'])<=Fraction(x['upper_exact']) and x['J_kAcm2']<=5+1e-10 and x['heat_W']>=0 for x in c)
lo=max(Fraction(x['lower_exact']) for x in c);hi=max(Fraction(x['upper_exact']) for x in c);assert lo==hi
assert len(d['tolerance'][0]['cases'])==32 and len(d['tolerance'][1]['cases'])==16
assert len(f['rows'])==20 and f['no_root_count']==20 and max(x['maximum_residual_K'] for x in f['rows'])< -118
print('R3 stored-result checks PASS; exact frozen-model optimum',float(lo),'thermal no-root cases',f['no_root_count'])
