"""Independent exact rational Taylor remainder and interval domain audit."""
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import json, mpmath
from mpmath import iv
iv.dps=45; I=iv.mpf
x=F(161,100); z=F(801,1600); u=F(1,3)
err=[x**35/factorial(35),x**34/factorial(34),z**23/factorial(23)/(1-z/24),2*u**49/(49*(1-u*u))]
assert all(a<b for a,b in zip(err,[F(1,10**27),F(1,10**27),F(1,10**25),F(1,10**22)]))
D=1/(1+iv.exp(I('.5')))-1/(1+iv.exp(I(2))); T0=I('.2')+4*iv.pi/30+I('.02')*iv.log(I(98))+(iv.pi/2-I('.14158'))/5
emin=1/(iv.exp(I(10))+2); assert emin.a>I('.00004539'); assert iv.sin(I('.14158'))**2>(I('.02')-2*emin)/(1-2*emin)
bounds=[D*I('.1')**2/T0,D*(iv.exp(I('.1'))-1)/(2*T0),D/8]
assert all(b.b<I('.0344247') for b in bounds)
# Exact total-tree accounting for completed DFS.
for name in ['certificate_dual_r08.json','certificate_full_reset_r08.json']:
    p=json.loads(Path(name).read_text());assert p['status']=='PASS' and p['boxes']==2*(p['direct']+p['gradient']+p['mean_value'])-1
out=dict(status='PASS',series_remainders=[str(a) for a in err],physical_outside_box_power_bounds=[str(b) for b in bounds],emin=str(emin),backend=mpmath.__version__,digits=iv.dps,scope='Independent domain and exact rational Taylor remainder checks; no independent formal proof of compiler/IEEE implementation.')
Path('audit_dual_r08.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
