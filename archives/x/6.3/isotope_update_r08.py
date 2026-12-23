#!/usr/bin/env python3
"""Use new He-4 energy enclosure to update the older direct isotope comparison."""
from fractions import Fraction as F
from pathlib import Path
import json
from observables_r03 import outward
x=json.loads(Path('isotope_r07_results.json').read_text());a=json.loads(Path('energy_r08_trial.json').read_text());L3,U3=map(F,x['E3_Ha']);L4,U4=map(F,[a['lower'],a['upper']]);M3,M4=map(F,[x['mass_3'],x['mass_4']]);th=-2*M4/(1+M4)+2*M3/(1+M3);C=2*F('3289841960250000')/10**6;prev=tuple(map(F,x['I4_minus_I3_MHz']));z=(max(prev[0],(th+L3-U4)*C),min(prev[1],(th+U3-L4)*C));assert z[0]<=z[1];out={'old_MHz':outward(*prev),'new_MHz':outward(*z),'width_MHz':float(z[1]-z[0]),'scope':'spin-free point-nucleus nonrelativistic difference; not total measured isotope shift'};Path('isotope_update_r08_results.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
