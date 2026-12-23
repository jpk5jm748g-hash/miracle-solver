"""Numerical checks of sine-state phase protocol. Proof does not rely on these checks."""
import numpy as np,json,csv
from pathlib import Path
DATA=Path(__file__).resolve().parents[1]/'data'
rows=[]
for b in (1,2,4,8,16,32,64,128,256):
 k=np.arange(b+1);c=np.sqrt(2/(b+2))*np.sin((k+1)*np.pi/(b+2)); mu=np.cos(np.pi/(b+2)); phi=np.arange(4*(b+1))*2*np.pi/(4*(b+1)); theta=.413
 p=abs(np.exp(1j*np.outer(theta-phi,k))@c)**2/len(phi)
 mean=p@np.exp(1j*phi);var=p@abs(np.exp(1j*phi)-mean)**2
 assert abs(p.sum()-1)<1e-12 and abs(mean-mu*np.exp(1j*theta))<1e-12 and abs(var-(1-mu*mu))<1e-12
 rows.append(dict(block=b,register_qubits=int(np.ceil(np.log2(b+1))),normalization_error=float(abs(p.sum()-1)),first_moment_error=float(abs(mean-mu*np.exp(1j*theta))),variance=float(var),expected_squared_chord=float(2*(1-mu))))
with (DATA/'r10_phase_checks.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(json.dumps(rows,indent=2))
