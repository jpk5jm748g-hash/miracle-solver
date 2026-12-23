#!/usr/bin/env python3
"""R43 reference-three-level coherent control; dimensionless angular gap Δω=1.
Hamiltonian H/ℏΔω = diag(0,0,1) + u(t)(X_{-,0}+X_{0,+}).
Controls are mathematical scalar envelopes, not claims about electrode realizability.
"""
import numpy as np, json, sys, time
from pathlib import Path
from scipy.linalg import eigh, expm
from scipy.optimize import minimize
from scipy.constants import hbar,electron_mass,pi
D=np.diag([0.,0.,1.]); V=np.array([[0.,1.,0.],[1.,0.,1.],[0.,1.,0.]])
X=np.zeros((3,3)); X[1,2]=X[2,1]=1.
TARGET=expm(-1j*np.pi/4*X)
S=np.diag([1.,-1.,1.])
ROOT=Path(__file__).resolve().parent

def gate_and_der(u,dt):
    N=len(u); mat=[]; der=[]
    for uj in u:
        eig,vec=eigh(D+uj*V)
        ph=np.exp(-1j*eig*dt)
        U=(vec*ph)@vec.T
        ev=vec.T@V@vec
        den=eig[:,None]-eig[None,:]
        diff=ph[:,None]-ph[None,:]
        K=np.zeros((3,3),dtype=complex)
        np.divide(diff,den,out=K,where=abs(den)>1e-12)
        np.fill_diagonal(K,-1j*dt*ph)
        dU=vec@(ev*K)@vec.T
        mat.append(U);der.append(dU)
    # pref[j]= U_{j-1}...U_0; suff[j]=U_{N-1}..U_{j+1}
    pref=[np.eye(3,dtype=complex)]
    for U in mat:pref.append(U@pref[-1])
    suff=[None]*N;s=np.eye(3,dtype=complex)
    for j in range(N-1,-1,-1):suff[j]=s;s=s@mat[j]
    return pref[-1], [suff[j]@der[j]@pref[j] for j in range(N)]

def objective(x,T):
    Ug,dU=gate_and_der(x,T/len(x))
    z=np.trace(TARGET.conj().T@Ug)
    f=1-abs(z)**2/9
    grad=np.array([-2*np.real(z.conjugate()*np.trace(TARGET.conj().T@du))/9 for du in dU])
    return f,grad

def solve(T=2*np.pi,N=64, umax=4,seed=2,restarts=5,maxiter=300):
    rng=np.random.default_rng(seed)
    best=None
    for restart in range(restarts):
        if restart==0:
            x0=np.zeros(N)
        elif restart==1:
            x0=np.sin(np.linspace(0,2*np.pi,N))*umax*.4
        else:
            x0=rng.uniform(-.8*umax,.8*umax,N)
        st=time.perf_counter()
        opt=minimize(lambda x: objective(x,T),x0,jac=True,method='L-BFGS-B',bounds=[(-umax,umax)]*N, options={'maxiter':maxiter,'ftol':1e-15,'gtol':1e-10,'maxls':40})
        if best is None or opt.fun<best.fun:best=opt
        print('restart',restart,'error',opt.fun,'nit',opt.nit,'seconds',round(time.perf_counter()-st,2),flush=True)
        if best.fun<1e-10:break
    U,_=gate_and_der(best.x,T/N)
    W=S@U@S
    Uminus=gate_and_der(-best.x,T/N)[0]
    assert np.linalg.norm(Uminus-W)<1e-12
    z=np.trace(TARGET.conj().T@U)
    phase=np.angle(z)
    aligned=U*np.exp(-1j*phase)
    opnorm=np.linalg.norm(aligned-TARGET,ord=2)
    worst=np.linalg.norm(Uminus-np.exp(1j*phase)*S@TARGET@S,ord=2)
    w=hbar/(electron_mass*(20e-6)**2)
    result={'objective':float(best.fun),'T_dimensionless':T,'T_seconds':T/w,'N':N,'control_max_abs':float(np.max(abs(best.x))), 'control_bound':umax,'max_control_angular_rate_rad_per_s':float(np.max(abs(best.x))*w), 'optimal_phase':float(phase),'opnorm_difference':float(opnorm),'ancilla_symmetry_error':float(np.linalg.norm(Uminus-S@U@S)),'minus_opnorm_difference':float(worst),'gate_first_basis_pop':list(map(float,abs(U[:,1])**2)),'controls':list(map(float,best.x)), 'niter':int(best.nit),'success':bool(best.success)}
    (ROOT/'control_optimization.json').write_text(json.dumps(result,indent=2))
    return result
if __name__=='__main__':
    T=float(sys.argv[1]) if len(sys.argv)>1 else 2*np.pi
    result=solve(T=T)
    print('RESULT',result['objective'],result['opnorm_difference'],result['T_seconds'],flush=True)
