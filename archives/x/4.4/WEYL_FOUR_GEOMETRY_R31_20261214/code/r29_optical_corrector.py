import math,json
from pathlib import Path
# Lebesgue measure on [0,1], exact elementary integrals.
rows=[]
for b in [0.1,0.01,0.001,0.0001]:
    S=2*math.atan(1/b)
    norm=(math.atan(1/b)-b/(1+b*b))/2
    residual=(math.atan(1/b)+b/(1+b*b))/2
    assert abs(norm+residual-S/2)<1e-14
    assert abs(norm-math.pi/4)<b
    assert abs(residual-math.pi/4)<b
    rows.append(dict(b=b,S=S,b_corrector_norm_squared=norm,residual_squared_over_b=residual))
Path('data/r29_checks.json').write_text(json.dumps(dict(model='abstract uniform optical measure, not Weyl',rows=rows),indent=2))
