#!/usr/bin/env python3
"""Preserve historical R04 observable file while calculating R05 states."""
import json
from pathlib import Path
from observables_r04 import calc
out=[]
for p in ['he_r04_26_1_finite.json','he_r04_20_0_finite.json']:
    out.append(calc(p))
    Path('observables_r05_results.json').write_text(json.dumps(out,indent=2)+'\n')
