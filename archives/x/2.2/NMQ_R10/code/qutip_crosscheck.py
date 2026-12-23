"""Optional independent QuTiP 5 cross-check, not run in R01 environment."""
import numpy as np
import qutip as qt
from pathlib import Path
import csv
I=qt.qeye(2); X=qt.sigmax(); Z=qt.sigmaz(); plus=(qt.basis(2,0)+qt.basis(2,1)).unit(); rho=qt.tensor(qt.ket2dm(plus),I/2)
omegas=[0,.65,1.4,2.5]; T=8.; times=np.arange(1,41)*.3
for j,o in enumerate(omegas):
 H=(o*qt.tensor(I,X)+qt.tensor(Z,Z))/2
 for t in times:
  U=(-1j*t*H).expm(); red=(U*rho*U.dag()).ptrace(0); p=(1+qt.expect(X,red))/2
  expected=1-np.sin(t*np.sqrt(o*o+1)/2)**2/(o*o+1)
  assert abs(p-expected)<1e-11
 # Toggling frame cross-check of the best sequence.
 R=rho
 for s in [1]*4+[-1]*4:
  U=(-1j*(o*qt.tensor(I,X)+s*qt.tensor(Z,Z))/2).expm(); R=U*R*U.dag()
 f=(1+qt.expect(X,R.ptrace(0)))/2
 D=Path(__file__).resolve().parents[1]/'data'
 rows=list(csv.DictReader((D/'control_certificates.csv').open())); row=next(r for r in rows if r['sequence']=='++++----')
 assert abs(f-float(row[f'F_{j}']))<1e-11
print('QuTiP independent cross-check passed.')
