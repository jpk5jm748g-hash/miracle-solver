# quick sanity check (not a proof): complete error of lam*U + (1-lam)*R_tau vs R_sigma
import numpy as np
from scipy.optimize import minimize
from scipy.stats import unitary_group
rng=np.random.default_rng(1)
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1])
def rho(v): return 0.5*(np.eye(2)+v[0]*X+v[1]*Y+v[2]*Z)
def dist(s,lam,U,t,trials=8):
    sig=rho([0,0,s]); tau=rho(t)
    def f(x):
        A=(x[:4]+1j*x[4:]).reshape(2,2); A/=np.linalg.norm(A)
        P=np.outer(A.ravel(),A.ravel().conj())
        om=A.T@A.conj()
        UU=np.kron(U,np.eye(2))
        out=lam*UU@P@UU.conj().T+(1-lam)*np.kron(tau,om)
        return -0.5*np.abs(np.linalg.eigvalsh(out-np.kron(sig,om))).sum()
    return max(-minimize(f,rng.standard_normal(8),method='Nelder-Mead',options={'maxiter':3000}).fun for _ in range(trials))
worst=9
for k in range(40):
    s=rng.uniform(0.05,1);lam=rng.uniform(0,1);U=unitary_group.rvs(2,random_state=k)
    t=rng.standard_normal(3);t*=s*rng.uniform(0,1)/np.linalg.norm(t)
    d=dist(s,lam,U,t); b=lam*(3+s*s)/4
    worst=min(worst,d-b)
print('min(d - bound) over random controls:',worst)
for s in [0.3,0.8]:
    for lam in [0.2,0.7]:
        print(s,lam,dist(s,lam,np.eye(2),[0,0,s]),lam*(3+s*s)/4)
