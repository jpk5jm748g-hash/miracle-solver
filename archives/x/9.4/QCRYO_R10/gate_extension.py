#!/usr/bin/env python3
"""Evaluate the unchanged R01 single-qubit pulse at the new lifetime target."""
from pathlib import Path
import json
p=Path(__file__).resolve().parent
source=(p/'simulate.py').read_text().split('gates=[gate(')[0]
ns={'__file__':str(p/'simulate.py')};exec(source,ns);ns['T1']=1e-3
r=ns['gate'](80e-9,-1.,False,2e-11)
(p/'gate_1ms.json').write_text(json.dumps(r,indent=2)); print(r)
