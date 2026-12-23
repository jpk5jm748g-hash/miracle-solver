"""Reproduction of the successful R04 external cross-checks using cumulative records.
Run in Deepnote with QuTiP 5.3.1, NumPy, SciPy. The original receipts are in data/r04_deepnote_runs.json.
The historic R01 and R02 independent scripts remain in the package.
"""
import numpy as np, qutip as qt, json, subprocess, sys
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from fractions import Fraction
root=Path(__file__).resolve().parents[1]
for name in ['qutip_crosscheck.py','r02_qutip_crosscheck.py']:
 subprocess.check_call([sys.executable,str(root/'code'/name)])
I=qt.qeye(2); X=qt.sigmax(); Z=qt.sigmaz(); plus=(qt.basis(2,0)+qt.basis(2,1)).unit();rho=qt.tensor(qt.ket2dm(plus),I/2)
err=[]
for o in [0,.65,1.4,2.5]:
 H=(o*qt.tensor(I,X)+qt.tensor(Z,Z))/2
 for t in np.arange(1,41)*.3:
  U=(-1j*t*H).expm();p=(1+qt.expect(X,(U*rho*U.dag()).ptrace(0)))/2
  ref=1-np.sin(t*np.sqrt(o*o+1)/2)**2/(o*o+1);err.append(abs(p-ref))
assert max(err)<1e-11
print('QuTiP Ramsey cases',len(err),'max error',max(err),'version',qt.__version__)
# Both channels in the exact two-collision comb are replacers sharing a classical flag.
i=np.eye(2); c=sum(np.kron(np.kron(np.kron(np.diag([1-b,b]),i),np.diag([1-b,b])),i)/2 for b in (0,1))
c1=np.kron(i/2,i); causal=np.trace(c.reshape(4,2,2,4,2,2),axis1=1,axis2=4).reshape(8,8)
assert np.max(abs(causal-np.kron(c1,i)))==0
print('Comb trace',np.trace(c),'minimum eigenvalue',np.min(np.linalg.eigvalsh(c)))
# Check four inverse branches for 101 retention values.
ket=np.array([1,0,0,1])/np.sqrt(2);phi=np.outer(ket,ket)
P=[i,X.full(),qt.sigmay().full(),Z.full()]; errors=[]
for j in range(101):
 r=j/100; weights=[(1+3*r)/4]+[(1-r)/4]*3;vals=[]
 for D in P:
  out=sum(w*np.kron(i,D@A)@phi@np.kron(i,D@A).conj().T for w,A in zip(weights,P))
  vals.append(np.trace(phi@out).real)
 errors.append(abs(max(vals)-weights[0]))
assert max(errors)<1e-12
print('Pauli branch cases',404,'max error',max(errors))
# Continuous R03 two-quadrature points, using the retained rational intervals.
v2=json.loads((root/'data/r02_summary.json').read_text());v3=json.loads((root/'data/r03_platform_fourier_summary.json').read_text())
# Explicit inputs copied from original selected points; see Deepnote receipt for original outputs.
records={'superconducting':(.5,('65651/250000','114251/250000'),.670342731323,.67960168516),'atomic':(-.5,('40269/125000','77863/200000'),.829170820467,.830916283733),'solid_spin':(-.5,('76921/250000','189623/500000'),.637636933135,.639505164258)}
for name,(a,p,lo,hi) in records.items():
 H=np.array(v2[name]['model_H_hundredths'])/100;G=np.array(v2[name]['model_G_hundredths'])/100;n=len(H);d=n//2
 h=qt.Qobj(H,dims=[[d,2],[d,2]]);g=qt.Qobj(G,dims=[[d,2],[d,2]])
 u=lambda t:np.pi/2+a*np.cos(np.pi*t)
 U=qt.propagator([h,[g,lambda t:u(t)]],2.,options={'atol':1e-11,'rtol':1e-11,'nsteps':10000}).full()
 sol=solve_ivp(lambda t,y:(-1j*(H+u(t)*G)@y.reshape(n,n)).ravel(),[0,2],np.eye(n,dtype=complex).ravel(),method='DOP853',rtol=1e-12,atol=1e-13)
 assert sol.success
 discrepancy=float(np.max(abs(U-sol.y[:,-1].reshape(n,n))));assert discrepancy<1e-8
 f=np.array([np.sum(abs(U[2:4,e]+U[0:2,2+e])**2)/4 for e in (0,1)]);ps=[float(Fraction(x)) for x in p]
 score=min((1-x)*f[0]+x*f[1] for x in ps)-.01*a*a;assert lo<=score<=hi
 print(name,'score',score,'propagator discrepancy',discrepancy)
