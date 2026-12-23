#!/usr/bin/env python3
"""Independent tuple-word exact residual verification (no optimizer)."""
from verify_r2 import act
from fractions import Fraction
from pathlib import Path
import json
root=Path(__file__).resolve().parent
v=json.loads((root/'drude_r7.json').read_text());X={}
for w,c in v['coefficients'].items():
    s=tuple(map(int,w));X[s]=c;X[s[::-1]]=-c
r=act(X)
r[(2,3)]=r.get((2,3),0)-v['scale'];r[(3,2)]=r.get((3,2),0)+v['scale']
q=Fraction(sum(c*c for c in r.values()),v['scale']**2)
assert q==Fraction(v['exact'])
result={'status':'PASS','backend':'independent tuple Pauli product','trial_terms':len(X),'residual_terms':sum(bool(c) for c in r.values()),'exact':str(q)}
(root/'independent_drude_r7.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
