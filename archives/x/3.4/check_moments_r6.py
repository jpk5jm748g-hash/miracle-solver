"""Independent word implementation, compared with bitmask computation."""
from verify_r2 import act
from pathlib import Path
import json
root=Path(__file__).resolve().parent
rows=json.loads((root/'moments_r6.json').read_text());p={(2,3):1,(3,2):-1}
for r,row in enumerate(rows):
 assert row['r']==r and sum(c*c for c in p.values())==row['moment'] and len(p)==row['orbits']
 print(r,len(p),flush=True)
 if r+1<len(rows):p=act(p)
(root/'independent_moments_r6.json').write_text(json.dumps({'status':'PASS','moment_count':len(rows),'backend':'tuple Pauli multiplication','highest_order':2*(len(rows)-1)},indent=2)+'\n')
