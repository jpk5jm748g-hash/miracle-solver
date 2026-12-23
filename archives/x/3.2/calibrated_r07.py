"""Exact conditional-channel calibration for the reusable trit (ordinary float diagnostics)."""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from verify_r07 import *
from verify_r06 import finiteV

def cal(m,e,l,p=None):
    q=np.array([1-2*e,e,e]);E=THETA*np.log(q[0]/q[1]);M,B=m['M'],m['B']
    if p is None:p=stat(kernel(m,e,l,E)[0])
    nu=np.zeros((4,3))
    for i in range(4):
      for b in range(3):
       for j in range(4):nu[:,(b+J[i,j])%3]+=p[3*i+b]*M[i,j]*B[j]
    v=0.;F=[];res=0.
    for r in range(3):
        K=np.array([[(1-l)*q[(k-j)%3]+l*int(k==(r+j)%3) for k in range(3)]for j in range(3)])
        f=np.linalg.solve(K,[0,1,-1]);F.append(f.tolist());res=max(res,np.max(abs(K@f-[0,1,-1])))
        vv=K@(f*f)-np.array([0,1,1]);v+=sum(nu[i,r]*M[i,j]*vv[J[i,j]%3] for i in range(4) for j in range(4))
    N=100;return (N*m['mu'])**2/(finiteV(m,N)+N*v),v,F,res

def f(z):
    x,y,e,w=z;l=np.sin(w)**2;E=THETA*np.log((1-2*e)/e);m=model(PH,PC,x,y);heat=E*(1-3*e)*(1-l)*geometric(m,l);T=x+y+.2+4*np.pi/30+E+(np.pi/2-w)/5
    return (m['mu']-heat-AUX)/T,cal(m,e,l)[0],2*e+l*(1-2*e)
def main():
    rng=np.random.default_rng(705);worst=0.;zeroerr=0.
    for _ in range(100):
        x,y,e,l=rng.uniform(.15,1.55),rng.uniform(.15,5),rng.uniform(.001,.05),rng.uniform(0,.2);m=model(PH,PC,x,y);c=cal(m,e,l);worst=max(worst,c[-1]);noise=2*e/(1-3*e)**2+3*e*m['s']*m['pneq']/(1-3*e);zeroerr=max(zeroerr,abs(cal(m,e,0)[1]-noise))
    sol=minimize(lambda z:-f(z)[0],[1.51,3.05,.0085,.023],bounds=[(.1,np.pi/2),(.1,8),(E_MIN,.01),(0,WMAX)],constraints=[{'type':'ineq','fun':lambda z:f(z)[1]-16},{'type':'ineq','fun':lambda z:.02-f(z)[2]}],method='SLSQP',options={'ftol':1e-12,'maxiter':200})
    b=calc(1.45156445,2.47189103,.00790856,True);m=model(PH,PC,b['x'],b['y']);print('unconstrained calibrated',cal(m,b['e'],b['retention']));print('opt',sol.success,sol.x,f(sol.x))
    # A rounded feasible witness must be chosen and certified separately.
    witness=np.array([1.51235778,3.05091294,.00863865,.01590606]);print('witness',witness,f(witness));
    data=dict(random_cases=100,max_channel_inverse_residual=float(worst),max_full_reset_noise_residual=float(zeroerr),mean_power_candidate_calibrated_precision=cal(m,b['e'],b['retention'])[0],numerical_constrained_candidate=sol.x.tolist(),numerical_constrained_metrics=f(sol.x),rounded_witness=witness.tolist(),rounded_witness_metrics=f(witness));assert worst<1e-12 and zeroerr<1e-12
    Path(__file__).with_name('results_calibrated_r07.json').write_text(json.dumps(data,indent=2)+'\n')
if __name__=='__main__':main()
