#!/usr/bin/env python3
"""Energy ledger and additional circuit requirements; no equipment characterization."""
import json,math
from pathlib import Path
from fractions import Fraction as F
P=Path(__file__).resolve().parent
ns={'__file__':str(P/'r04_bus.py')};exec((P/'r04_bus.py').read_text().split('bounds=[ceiling')[0],ns)
res=[]
for L in ['8e-9','5e-10','2e-10']:
 ns['Ln']=F(L)
 for df in [500000,10000000,35000000]:
  v=ns['ceiling'](df,100000,'.0005');res.append(dict(L_H=L,band_Hz=df,ceiling=v['ceiling_s_inv'],exact_fraction=v['exact_fraction']))
h=6.62607015e-34;k=1.380649e-23;f=5e9;T=.020;g=2*math.pi*10;n=1/math.expm1(h*f/(k*T));Troom=300
b=json.load(open(P/'r06_budget.json')); power=[x['allocated_wall_J_per_round']/1.059155e-6 for x in b['thermal']];gap=power[0]-power[2];out=dict(filter=res,thermal_photon_20mK=n,upward_drive_rate_20mK=g*n,temperature_for_thermal_population_1e4_K=h*f/(k*math.log(9999)),warm_minus_lowpower_base_wall_W=gap,additional_4K_exergy_W_per_W=Troom/4.2-1,additional_20mK_exergy_W_per_W=Troom/.020-1,allowed_cold_power_if_entire_gap_W=gap/(Troom/.020-1),scope='Thermal equilibrium bath, reversible exergy lower bounds, fixed base allocation; excludes measured refrigeration maps and added control work.')
(P/'r07_thermal.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items() if k!='filter'})
