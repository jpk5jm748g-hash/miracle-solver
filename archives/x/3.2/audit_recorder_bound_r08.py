from mpmath import iv
import json
from pathlib import Path
iv.dps=45;I=iv.mpf
ph=1/(1+iv.exp(I('.5')));pc=1/(1+iv.exp(I(2)));D=ph-pc;B=ph+pc-2*ph*pc
k=I('.02')*I('.85')*iv.log(I(18))*I('.98')*I('.97')*B/D
U=(1-k)*I('.03443475');Tmax=iv.pi/2+D/I('.02525129')+I('.2')+4*iv.pi/30+I('.2')+iv.pi/10;over=2*iv.pi/30+iv.pi/(10*101);U2=U*Tmax/(Tmax+over)
assert U2.b<I('.03138665')
out=dict(status='PASS',kappa=str(k),time_cap=str(Tmax),upper=str(U2),certified_global_upper='.03138665',certified_feasible_lower='.02525129',scope='Specified N=100 finite recorder bank, u<=.05 and precision>=16; loose analytic upper, not tight optimization')
Path('audit_recorder_bound_r08.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
