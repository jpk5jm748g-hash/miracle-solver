"""Direct reassembly of R35 finest P1 discretization. Complex Schur samples, not continuum enclosures."""
import json, sys, platform
import numpy as np
import r35_external_port_fem as f
f.SHEAR=.0004
last=json.loads((f.root/'results/r35_fem.json').read_text())['rows'][-1]
a=f.prepare(tuple(last['mesh']))
rows=[]
for i,x in enumerate(np.linspace(-f.beta,f.beta,81)):
    D,U,res=a['resp'](f.om0*np.sqrt(1+x),f.loss)
    rows.append({'i':i,'x':float(x),'D_real':D.real.tolist(),'D_imag':D.imag.tolist(),'relative_residual':float(res)})
    if i%10==0:print(i,D,res,flush=True)
out={'scope':__doc__,'mesh':last['mesh'],'internal_dof':a['ni'],'tetrahedra':len(a['t']),'rows':rows,'center_loss':f.loss,'environment':{'python':sys.version,'numpy':np.__version__,'scipy':__import__('scipy').__version__,'platform':platform.platform()},'note':'No verified assembly rounding or exact sparse algebra bounds. Samples require independently justified error enclosure for a formal numerical certificate.'}
(f.root/'results/r37_response.json').write_text(json.dumps(out,indent=2)+'\n')
