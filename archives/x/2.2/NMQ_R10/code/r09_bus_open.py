"""Number-conserving vacuum+one-excitation logical Lindblad check; numeric diagnostics only."""
from pathlib import Path
import numpy as np,csv,json
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'; c=json.loads((DATA/'r09_bus_certificate.json').read_text());T=60e-9
r=c['direct_r_MHz']*1e6;j=c['J_MHz']*1e6;d=c['detuning_MHz']*1e6
H=np.array([[0,0,0,0],[0,0,r,j],[0,r,0,j],[0,j,j,d]],float)
I=np.eye(2); p=np.zeros(8,complex);p[[0,5]]=1/np.sqrt(2);rho=np.outer(p,p.conj())
phase=-np.exp(-2j*np.pi*r*T)
# Bell success effect on reference and memory, after discarding S/B. For excitation-limited space,
# the memory |0> sectors with S or B excited have no paired memory |1> sectors.
E=np.zeros((8,8),complex);v=np.zeros(8,complex);v[0]=1/np.sqrt(2);v[6]=np.conj(phase)/np.sqrt(2);E+=np.outer(v,v.conj());E[1,1]=E[3,3]=.5
J=[]
for i in range(1,4):
 a=np.zeros((4,4));a[0,i]=1; J.append(np.kron(I,a)*np.sqrt(T/50e-6)); z=np.eye(4);z[i,i]=-1;J.append(np.kron(I,z)*np.sqrt(T/(2*100e-6)))
D=[a.conj().T@a for a in J]
rows=[]
for sg in (-1,0,1):
 for sd in (-1,0,1):
  for sr in (-1,0,1):
   W=H.copy(); W[1,1]+=sd*1e4; W[2,2]-=sd*1e4; W[3,3]+=sd*1e4; W[1,2]+=sr*1e4;W[2,1]+=sr*1e4
   W[1,3]+=sg*1e4;W[3,1]+=sg*1e4;W[2,3]-=sg*1e4;W[3,2]-=sg*1e4
   A=2*np.pi*T*np.kron(I,W)
   def f(t,x):
    x=x.reshape(8,8);y=-1j*(A@x-x@A)
    for a,b in zip(J,D): y+=a@x@a.conj().T-(b@x+x@b)/2
    return y.ravel()
   vls=[]
   for tol in (1e-9,1e-11):
    s=solve_ivp(f,[0,1],rho.ravel(),method='DOP853',rtol=tol,atol=tol/100);assert s.success
    x=s.y[:,-1].reshape(8,8);vls.append(float(np.trace(E@x).real))
   assert vls[-1]>=c['robust_RWA_lower']-1e-9
   rows.append(dict(gain_entry_sign=sg,detuning_sign=sd,direct_entry_sign=sr,fidelity=vls[-1],tolerance_difference=abs(vls[-1]-vls[0]),trace_residual=float(abs(np.trace(x)-1)),min_eig=float(np.linalg.eigvalsh((x+x.conj().T)/2)[0])))
with (DATA/'r09_bus_open.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
out={'cases':len(rows),'integrations':2*len(rows),'numerical_min':min(r['fidelity'] for r in rows),'numerical_max':max(r['fidelity'] for r in rows),'max_tolerance_difference':max(r['tolerance_difference'] for r in rows),'max_trace_residual':max(r['trace_residual'] for r in rows),'min_numerical_eig':min(r['min_eig'] for r in rows),'analytic_RWA_lower':c['robust_RWA_lower'],'scope':'27 selected corners/centers of logical RWA model; not complete noise uncertainty enumeration; uniform Duhamel bound covers all stipulated matrix-entry errors'}
(DATA/'r09_bus_open_certificate.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
