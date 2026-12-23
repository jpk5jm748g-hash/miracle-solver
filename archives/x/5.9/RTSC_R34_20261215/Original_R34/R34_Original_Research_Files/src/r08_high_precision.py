#!/usr/bin/env python3
"""Independent 70 digit evaluation of the strict R08 witness and energies."""
from pathlib import Path
import json
import mpmath as mp
mp.mp.dps=75
root=Path(__file__).resolve().parent.parent
n=lambda s:mp.mpf(s)
kb=n('0.00008617333262145')
nu=2*mp.pi*kb*n('300')
s=n('.4');Om=n('.112');lam=n('5.2')
b=mp.exp(-s*s/2)
r=Om*Om/(Om*Om+nu*nu)
w=b*lam*(1+r)/(1+lam)
h_min=mp.exp(-n('.2')**2/32)
theta=lambda x:mp.jtheta(3,0,mp.exp(-x*x/2))
entries={}
for p0 in ['2.6','4.0']:
 p=n(p0)
 H=theta(s)*theta(p)**2
 bare=Om*mp.sqrt(1+2*lam*H)
 entries[p0]={'H0':mp.nstr(H,70),'bare_forward_eV':mp.nstr(bare,70)}
out={'precision_dps':mp.mp.dps,'Boltzmann_constant_declared_model_eV_per_K':mp.nstr(kb,30),
     'W_300':mp.nstr(w,70),'W_worst_holonomy':mp.nstr(w*h_min,70),'certified_decimal_lower_than_exact':'W_worst > 1.0224',
     'p_cases':entries}
(root/'results/r08_highprecision.json').write_text(json.dumps(out,indent=2))
assert w*h_min>n('1.0224')
assert n('.970') < mp.mpf(entries['2.6']['bare_forward_eV']) < n('.973')
print(json.dumps(out,indent=2))
