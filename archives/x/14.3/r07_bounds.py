from mpmath import iv
from pathlib import Path
import json
import r03_solver as r
iv.dps=60
I=iv.mpf
n=I('1.45');q=I('0.999');z=I('0.99');xi=I('0.0002');e=3*(1-iv.sqrt(1-1/n**2));eta=q*e/(1-q*z*(1-e));g=(1-xi)*(I(r.Ef)/I(r.Ep))*eta-1;p=I(r.B0)/(I(r.A0)*g);T=(I(r.d)/I(r.k))/iv.ln((1-p)/p);COP=I('0.4')*g
out={k:str(v) for k,v in dict(e_max=e,eta_max=eta,g_max=g,minimum_uniform_temperature=T,COP_upper=COP).items()}
Path('r07_bounds.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
