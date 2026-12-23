"""Final replay using the checkpoint from the completed optimization stage."""
from simulate_r07 import *
from scipy.constants import h,k
from scipy.linalg import expm
from pathlib import Path
import platform
c=np.array([.99836634,-.83441826,-.56834888]);dwell=42.615849157034944
# Staged checkpoint retains all computed scenarios even if later cases fail.
OUT=ROOT/'simulation_r07.json'
out={'model':'projected multilevel RWA with local phenomenological thermal Lindblad; not global Davies during pulses', 'pulse':{'duration_ns':Tp,'amplitude_scale':c[0],'carrier_offset_MHz':c[1],'drag_ns':c[2],'isolated_preparation_infidelity_at_optimizer':1.4062084829902233e-12,'optimizer_converged':False,'evaluations':256,'note':'iteration cap; feasible candidate, not a certified global optimum; rounded checkpoint'},'ramp_ns':Tr,'dwell_ns':dwell,'dwell_search_interval_ns':[25,60],'dwell_optimizer_note':'bounded scalar numerical search; not a global certificate','environment':{'python':platform.python_version(),'numpy':np.__version__},'convergence':[],'sweep':[]}
def save():OUT.write_text(json.dumps(out,indent=2)+'\n')
print('Start final replay',flush=True);save()
b=Pair(4).full(c,dwell,hold=1000,sample=12,extract=True);out['baseline']=b;save();print('baseline',b['eta_transfer'],b['eta_preparation_to_storage'],b['states'][3]['pB1'],b['cycle_ledger_GHz'],flush=True)
for d,tol in [(2,2e-8),(3,2e-8),(5,2e-8),(4,2e-10)]:
    o=Pair(d,rtol=tol).full(c,dwell);row={'d':d,'rtol':tol,'eta_transfer':o['eta_transfer'],'eta_prep':o['eta_preparation_to_storage'],'leak':o['states'][3]['leakS']+o['states'][3]['leakB'],'max_residual':max(abs(z['ledger_residual_GHz']) for z in o['stages'])};out['convergence'].append(row);save();print('convergence',row,flush=True)
# Reference and sensitivity cases; each is a full numerical integration, not a confidence bound.
for det,g,t1 in [(-5,1,100000),(-2,1,100000),(0,1,100000),(2,1,100000),(5,1,100000),(0,.9,100000),(0,1.1,100000),(0,1,10000),(0,1,300000),(-1,.98,50000),(1,1.02,50000)]:
    o=Pair(3,T1=t1,Tphi=1.5*t1,detMHz=det,gscale=g,rtol=2e-7).full(c,dwell);e=o['states'][3];row={'det_MHz':det,'gscale':g,'T1_ns':t1,'eta_transfer':o['eta_transfer'],'eta_prep':o['eta_preparation_to_storage'],'leak':e['leakS']+e['leakB'],'pB1':e['pB1'],'Wcontrol_GHz':o['Wcontrol_signed_GHz'],'max_residual':max(abs(z['ledger_residual_GHz']) for z in o['stages'])};out['sweep'].append(row);save();print('sweep',row,flush=True)
with (ROOT/'sweep_r07.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=out['sweep'][0]);w.writeheader();w.writerows(out['sweep'])
print('PASS completed numerical scenarios',flush=True)
