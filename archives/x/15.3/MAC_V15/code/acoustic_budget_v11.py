"""Pure-fluid numerical illustration of exact isothermal RP energy inequalities.
Uses previously retrieved EOS values; no new EOS solver or experimental data.
"""
import json, math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
e=json.loads((ROOT/'results/github_eos_v9.json').read_text());p=e['records'][-1]['properties']
mu=p['V'];rho=p['D'];pv=p['vapor_pressure'];sigma=p['surface_tension'];P0=e['P_Pa'];R0=5e-6;pg=P0-pv+2*sigma/R0
# use log1p and subtraction to retain precision at R0; U in J
U=lambda r:4*math.pi*((P0-pv)*(r**3-R0**3)/3+sigma*(r**2-R0**2)-pg*R0**3*math.log(r/R0))
lo=.9*R0;hi=1.1*R0;delta=min(U(lo),U(hi));fluence=4*mu*delta/(math.pi*hi**3);duration=1e-3
min_loss=256*math.pi*mu/(9*duration)*(hi**1.5-lo**1.5)**2
out=dict(provenance='V9 pure decane calculated properties at 341.15 K; assumed isothermal single bubble, radii and duration. Not a measured threshold, device specification or experimental efficiency.',rho=rho,mu=mu,pv=pv,sigma=sigma,P0=P0,R0=R0,pg0=pg,r_min=lo,r_max=hi,barriers_J=[U(lo),U(hi)],initial_energy_J=0.,pressure_fluence_strict_upper_Pa2_s=fluence,duration_s=duration,rms_pressure_sufficient_upper_Pa=math.sqrt(fluence/duration),min_viscous_cycle_loss_J=min_loss)
assert delta>0 and fluence>0 and min_loss>0
(ROOT/'results/acoustic_budget_v11.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
