"""Generic dual-rail CZ Lindblad benchmark; dimensionless duration 1.
No proprietary circuit or material parameters. Outputs are effective-model simulations."""
import json, platform, numpy as np, qutip as qt, scipy
from itertools import product
a=[qt.tensor(*[qt.destroy(2) if j==k else qt.qeye(2) for j in range(4)]) for k in range(4)]
n=[x.dag()*x for x in a]
bits=list(product((0,1),repeat=2))
b=[qt.tensor(*[qt.basis(2,k) for k in (1-x,x,1-y,y)]) for x,y in bits]
rows=[]
for loss,deph,delta in [(0.,0.,0.),(.001,.002,0.),(.01,.02,.03),(.1,.2,.1),(.5,.4,.2)]:
 H=(np.pi+delta)*n[1]*n[3]
 cs=[np.sqrt(loss)*x for x in a]+[np.sqrt(deph)*n[k] for k in (1,3)]
 vals=[];surv=[];errs=[]
 for i,(x,y) in enumerate(bits):
  for j,(u,v) in enumerate(bits):
   R=b[i]*b[j].dag()
   out=qt.mesolve(H,R,[0.,1.],cs,options={'atol':1e-12,'rtol':1e-11,'normalize_output':False,'method':'vern9'}).states[-1]
   z=b[i].overlap(out*b[j])
   expect=np.exp(-2*loss-.5*deph*((x-u)**2+(y-v)**2)-1j*(np.pi+delta)*(x*y-u*v))
   errs.append(abs(z-expect))
   vals.append(z*np.exp(1j*np.pi*(x*y-u*v)))
   if i==j:surv.append(sum(t.overlap(out*t).real for t in b))
 fe=float(np.mean(vals).real);s=float(np.mean(surv));assert max(errs)<2e-8
 rows.append({'loss':loss,'dephasing':deph,'phase_error_rad':delta,'code_survival':s,'entanglement_fidelity_unconditional':fe,'conditional_entanglement_fidelity':fe/s,'analytic_max_abs_difference':float(max(errs))})
 print(rows[-1],flush=True)
result={'python':platform.python_version(),'qutip':qt.__version__,'numpy':np.__version__,'scipy':scipy.__version__,'rows':rows}
open('dualrail_results.json','w').write(json.dumps(result,indent=2)+'\n')
