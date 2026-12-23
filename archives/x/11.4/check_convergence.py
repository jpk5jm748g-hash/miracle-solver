"""Independent local numerical repeat; no interval claim."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
p=Path(__file__).parent
r=json.loads((p/'local_results.json').read_text())
def h(t,T,d):
    phi=d*2*np.pi*t/T
    delta=.4*np.cos(phi); g=1+.4*np.sin(phi)
    return np.array([[delta-1j,g],[g,-delta+1j]],complex)
_,V=np.linalg.eig(h(0,1,1));V=V/np.linalg.norm(V,axis=0)
Fdiff=[];Pdiff=[];violations=[]
for T,d,k,F,P,PF in r['switch']:
    sol=solve_ivp(lambda t,y:-1j*h(t,T,d)@y,[0,T],V[:,k],method='DOP853',rtol=2e-13,atol=2e-15)
    assert sol.success
    q=sol.y[:,-1]; pp=np.vdot(q,q).real*np.exp(-4*T);ff=abs(np.vdot(V[:,1-k],q))**2/np.vdot(q,q).real
    Fdiff.append(abs(ff-F));Pdiff.append(abs(pp/P-1));violations.append(not (np.exp(-6*T)<=pp<=np.exp(-2*T)))
out={'max_absolute_F_difference':max(Fdiff),'max_relative_survival_difference':max(Pdiff),'survival_bound_violations':sum(violations),'note':'DOP853 vs RK45; empirical consistency, not certified ODE error enclosure.'}
(p/'convergence.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
