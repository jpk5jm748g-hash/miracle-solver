"""Extend the actual mixed-field Ising current moments, independent bitmask backend."""
from check_r5 import act,pack,dot
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parent
p={pack((2,3)):1,pack((3,2)):-1};rows=[]
old=json.loads((ROOT/'verification_r5.json').read_text())['moments']
for i in range(25):
 m=dot(p,p)
 if i<len(old):assert m==old[i]
 rows.append({'r':i,'moment':m,'orbits':len(p)});print(i,len(p),flush=True)
 if i<24:p=act(p)
(ROOT/'moments_r6.json').write_text(json.dumps(rows,indent=2)+'\n')
