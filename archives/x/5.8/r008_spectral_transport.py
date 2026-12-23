"""Exact perturbation budgets from the saved infinite-model certificates.
For equal-mass coupling measures, W1 in energy units must be below k_B T * g.
No measurement of the actual continuous-spectrum discrepancy is asserted.
"""
from pathlib import Path
from fractions import Fraction as F
import json
ROOT=Path(__file__).resolve().parent
out=[]
for r in json.loads((ROOT/'r008_pairing_tail.json').read_text()):
    T=F(r['T_K']);kb=F('0.00008617333262145')
    if 'vector' in r:
        g=F(-int(r['negative_quadratic_upper']),10**12*sum(v*v for v in r['vector']));assert g>0
    else:
        d=F(r['delta']);tau=F(r['tau_rational']);c=F(r['cross_rational'])
        lo=F(0);hi=min(d,1-tau)
        for _ in range(32):
            g=(lo+hi)/2
            if (d-g)*(1-tau-g)>c:lo=g
            else:hi=g
        g=lo;assert g>0 and d>g and 1-tau>g and (d-g)*(1-tau-g)>c
    out.append(dict(alat_bohr=r['alat_bohr'],T_K=r['T_K'],case=r['result'],g_exact=str(g),g_display=float(g),equal_mass_W1_eV_budget_exact=str(kb*T*g),equal_mass_W1_eV_budget_display=float(kb*T*g)))
(ROOT/'r008_transport_budgets.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps([{k:v for k,v in r.items() if not k.endswith('_exact')} for r in out],indent=2))
