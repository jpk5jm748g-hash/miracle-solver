from pathlib import Path
import json,numpy as np
from scipy.optimize import minimize
from optimize_R43 import objective,gate_and_der,S,TARGET
from numpy.linalg import norm
ROOT=Path(__file__).resolve().parent
old=json.loads((ROOT/'control_optimization.json').read_text()); u=np.array(old['controls']); T=old['T_dimensionless'];N=len(u)
x0=u-u.mean()
print('initial mean',u.mean(),'max x0',max(abs(x0)),flush=True)
opt=minimize(lambda x:objective(x,T),x0,jac=True,method='SLSQP',bounds=[(-4,4)]*N,
  constraints=[{'type':'eq','fun':lambda x:np.sum(x),'jac':lambda x:np.ones(N)}],
  options={'maxiter':1200,'ftol':1e-14, 'disp':False})
U,_=gate_and_der(opt.x,T/N)
phase=np.angle(np.trace(TARGET.conj().T@U))
op=norm(np.exp(-1j*phase)*U-TARGET,ord=2)
print('Result error objective',opt.fun,'opnorm',op,'mean',opt.x.mean(),'iter',opt.nit,'success',opt.success,flush=True)
out={**old,'controls':list(map(float,opt.x)),'objective':float(opt.fun),'opnorm_difference':float(op),'zero_area_angular_integral':float(np.sum(opt.x)*T/N),'control_max_abs':float(np.max(abs(opt.x))), 'optimal_phase':float(phase),'niter':int(opt.nit),'optimizer':'SLSQP zero area exact linear constraint','success':bool(opt.success)}
(ROOT/'R43_OPTIMIZATION_ZEROAREA.json').write_text(json.dumps(out,indent=2))
