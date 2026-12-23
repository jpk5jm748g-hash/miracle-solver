"""Optional QuTiP 5 verification. Not executed in the delivery environment.
Run after installing requirements-qutip.txt. Time is dimensionless, rates scaled by a.
"""
import numpy as np
import qutip as qt
from scipy.linalg import expm
from pathlib import Path
import json
p=json.loads((Path(__file__).resolve().parents[1]/'data/results.json').read_text())
a=p['kappa_Hz']/2; kappa=p['kappa_Hz']/a; gamma=p['gamma_Hz']/a; g=p['G_Hz']/a
m,o,b=[qt.tensor(*[qt.destroy(2) if i==j else qt.qeye(2) for i in range(3)]) for j in range(3)]
H=g*(m.dag()*b+b.dag()*m+o.dag()*b+b.dag()*o)
psi=qt.tensor(qt.basis(2,1),qt.basis(2,0),qt.basis(2,0)); times=np.linspace(0,15,301)
sol=qt.mesolve(H,psi,times,[np.sqrt(kappa)*m,np.sqrt(kappa)*o,np.sqrt(gamma)*b],e_ops=[m.dag()*m,o.dag()*o,b.dag()*b],options={'atol':1e-11,'rtol':1e-10})
A=np.diag([kappa,kappa,gamma])/2+1j*np.array([[0,0,g],[0,0,g],[g,g,0]])
ref=np.array([abs(expm(-A*t)[:,0])**2 for t in times]).T
err=np.max(abs(np.asarray(sol.expect)-ref)); assert err<1e-7
# Independent thermal-loss Fock check using truncated, normalized thermal state.
N=14; eta=p['external_eta']; nth=p['thermal_env']; theta=np.arccos(np.sqrt(eta))
x=qt.tensor(qt.destroy(N),qt.qeye(N)); y=qt.tensor(qt.qeye(N),qt.destroy(N))
U=(theta*(x.dag()*y-x*y.dag())).expm()
rho=qt.tensor(qt.fock_dm(N,1),qt.thermal_dm(N,nth)); out=(U*rho*U.dag()).ptrace(0)
fid=float(np.real(out[1,1])); assert abs(fid-p['one_photon_fidelity'])<1e-9
print({'one_excitation_max_error':float(err),'thermal_fock_fidelity':fid,'environment_omitted_tail':(nth/(1+nth))**(N-1)})
