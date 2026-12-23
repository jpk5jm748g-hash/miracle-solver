#!/usr/bin/env python3
"""Span-nine trial proposal; exact residual is the certificate, not optimizer tolerance."""
from verify_r3 import *
R=9; B=list(basis(R,0)); A,b=matrices(B)
old=next(t for t in json.loads((ROOT/'trials_r3.json').read_text()) if t['support']==8 and t['kind']=='drude')
x0=np.array([old['coefficients'].get(''.join(map(str,min(p))),0)/old['scale'] for p in B])
y=lsmr(A,b,atol=1e-10,btol=1e-10,maxiter=800,x0=x0)[0]
X,AX,c=trial(B,y);v=evaltrial(X,AX,F(0),'drude');assert v<=F(old['exact'])
result={'support':R,'basis':len(B),'kind':'drude','eta':'0','scale':S,'coefficients':c,'exact':str(v),'value':float(v),'solver':'SciPy LSMR (local trial proposal, 800 max iterations)','scipy':scipy.__version__}
(ROOT/'drude_r4.json').write_text(json.dumps(result,separators=(',',':'))+'\n');print(R,len(B),str(v),float(v),flush=True)
