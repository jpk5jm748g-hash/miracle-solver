#!/usr/bin/env python3
"""Reuse only the inherited exact rational common-port ceiling definitions."""
from pathlib import Path
import json
P=Path(__file__).resolve().parent
s=(P/'r04_bus.py').read_text().split('bounds=[ceiling')[0]
ns={'__file__':str(P/'r04_bus.py')};exec(s,ns)
x=[ns['ceiling'](df,100000,'.005') for df in [10000000,24000000]]
(P/'r06_loss.json').write_text(json.dumps(x,indent=2));print([(v['halfband_Hz'],v['ceiling_s_inv']) for v in x])
