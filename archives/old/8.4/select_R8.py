import json,glob
from pathlib import Path
p=Path(__file__).parent
r=[json.loads(f.read_text()) for f in sorted(p.glob('screen_*_R8.json'))]
v=[x for x in r if x['qualified'] and .03<=x['internal_K']<=.35]
b=max(v,key=lambda x:x['score'])
(p/'design_screen_R8.json').write_text(json.dumps(dict(candidates=r,selected=b,selection='maximize minimum of 3 adjacent samples with edge fraction >=0.70, internal power coupling 0.03–0.35'),indent=2))
print(b)
