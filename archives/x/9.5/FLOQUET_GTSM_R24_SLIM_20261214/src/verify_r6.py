#!/usr/bin/env python3
"""Independent full 6-qubit Schrödinger / GKSL checks for cumulative R6.
Includes deliberately noncommuting gauge noise; no stochastic sampling is needed
because exact pathwise immunity covers every locally integrable path.
"""
import json
import platform
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp

HERE = Path(__file__).resolve().parent.parent
L=3
J,g,h=0.67,0.41,0.23
alpha,omega=0.22,15.0
T=2*np.pi/omega
kappa=np.pi/T
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
D=2**(2*L)
ID=np.eye(D,dtype=complex)

def op(mat,site):
    a=[I]*(2*L); a[site]=mat
    out=a[0]
    for term in a[1:]: out=np.kron(out,term)
    return out
Xop=[op(X,i) for i in range(2*L)]
Zop=[op(Z,i) for i in range(2*L)]
P=[Zop[2*r]@Zop[2*r+1] for r in range(L)]
Gx=[Xop[2*r+1] for r in range(L)]
Lz=[Zop[2*r] for r in range(L)]
Lx=[Xop[2*r]@Xop[2*r+1] for r in range(L)]
K=sum((ID-p)/2 for p in P)
M=np.eye(D,dtype=complex)
for p in P: M=M@p
B=sum(Xop[2*r] for r in range(L))
H=sum(J*Lz[r]@Lz[(r+1)%L] + g*Lx[r]+h*Lz[r] for r in range(L))
j=2*abs(J)+abs(g)+abs(h)

def norm(a): return float(np.linalg.norm(a,2))

def V(t):
    W=expm(-1j*alpha*np.sin(omega*t)*B)
    A=expm(-1j*kappa*t*K)
    return W@A, W

def h_lab(t):
    v,w=V(t)
    return w@H@w.conj().T + alpha*omega*np.cos(omega*t)*B + kappa*w@K@w.conj().T

def xi_z(r,t):return 0.23*np.sin((1+0.13*r)*t+0.1*r)
def xi_x(r,t):return 0.19*np.cos((1.4+0.09*r)*t+0.2*r)

def e_rot(t):
    return sum(xi_z(r,t)*P[r]+xi_x(r,t)*Gx[r] for r in range(L))

def h_noisy(t):
    v,_=V(t)
    return h_lab(t) + v@e_rot(t)@v.conj().T

rng=np.random.default_rng(20261117)
psi=rng.normal(size=D)+1j*rng.normal(size=D);psi/=np.linalg.norm(psi)

def integrate_vec(generator,tf):
    sol=solve_ivp(lambda t,y:-1j*generator(t)@y,(0.,tf),psi,
                 rtol=2e-11,atol=1e-12,method='DOP853')
    assert sol.success,sol.message
    return sol.y[:,-1],sol.nfev

checks={}
checks['logical_algebra_max']=max(norm(Lx[r]@Lz[r]+Lz[r]@Lx[r]) for r in range(L))
checks['gauge_algebra_max']=max(norm(Gx[r]@P[r]+P[r]@Gx[r]) for r in range(L))
checks['logical_gauge_commutators_max']=max(norm(A@G-G@A) for A in Lx+Lz for G in Gx+P)
checks['gauge_noise_noncommutator_norm']=norm(P[0]@Gx[0]-Gx[0]@P[0])
checks['many_body_is_noncommuting']=norm((Lz[0]@Lz[1])@Lx[0]-Lx[0]@(Lz[0]@Lz[1]))
checks['energy_noise_commutators_max']=max(norm(H@A-A@H) for A in P+Gx)
checks['local_gauge_holonomy_commutator']=norm(H@M-M@H)
checks['control_holonomy_endpoint']=norm(V(T)[0]-M)
checks['hamiltonian_noncommuting_time_norm']=norm(h_lab(0.11*T)@h_lab(0.37*T)-h_lab(0.37*T)@h_lab(0.11*T))
Uclosed=expm(-1j*T*H)
checks['floquet_exact_unitarity']=norm((M@Uclosed).conj().T@(M@Uclosed)-ID)
checks['two_cycle_identity']=norm((M@Uclosed)@(M@Uclosed)-expm(-2j*T*H))

out={}
eref=float(np.real(np.vdot(psi,H@psi)))
for tf in [T,2*T]:
    v,_=V(tf)
    p,n=integrate_vec(h_noisy,tf)
    q=v@H@v.conj().T
    energy=float(np.real(np.vdot(p,q@p)))
    out[f'{tf/T:.0f}_periods']={
      'nfev':n,'state_norm_error':abs(np.linalg.norm(p)-1),
      'dressed_energy_error':abs(energy-eref),
      'bare_energy_error':abs(np.vdot(p,H@p).real-eref)}
    # Integrate gauge only in the rotating frame; it must reproduce LAB solution.
    def hr(t):return H+e_rot(t)
    pr,nr=integrate_vec(hr,tf)
    out[f'{tf/T:.0f}_periods']['lab_vs_rotated_state_error']=float(np.linalg.norm(p-v@pr))
    # exact reduced logical observable predictions even for a correlated initial state
    for label,observable in [('Zlogical0',Lz[0]),('Xlogical1',Lx[1])]:
        pred=float(np.real(np.vdot(psi,(expm(1j*tf*H)@observable@expm(-1j*tf*H))@psi)))
        dressed=v@observable@v.conj().T
        observed=float(np.real(np.vdot(p,dressed@p)))
        out[f'{tf/T:.0f}_periods'][f'logical_{label}_error']=abs(pred-observed)

# Markov dynamics in the rotating frame for two noncommuting Hermitian jumps per rung.
gammax,gammaz=0.19,0.28
rho0=np.outer(psi,psi.conj());
def rhs(t,y):
    rho=y.reshape(D,D)
    dr=-1j*(H@rho-rho@H)
    for r in range(L):
        dr+=gammax*(Gx[r]@rho@Gx[r]-rho)
        dr+=gammaz*(P[r]@rho@P[r]-rho)
    return dr.ravel()
sol=solve_ivp(rhs,(0.,T),rho0.ravel(),rtol=2e-10,atol=1e-11,method='DOP853')
assert sol.success
rho=sol.y[:,-1].reshape(D,D)
markov={
    'nfev':sol.nfev,
    'trace_error':abs(np.trace(rho)-1),
    'energy_error':abs(np.trace(H@rho).real-np.trace(H@rho0).real),
    'Z_gauge_decay_error':abs(np.trace(P[0]@rho)-np.exp(-2*gammax*T)*np.trace(P[0]@rho0)),
    'X_gauge_decay_error':abs(np.trace(Gx[1]@rho)-np.exp(-2*gammaz*T)*np.trace(Gx[1]@rho0)),
}
# Exact Hilbert--Schmidt trace identity for an incompatible Hermitian error.
F=Xop[0]
adj=-0.5*(F@(F@H-H@F)-(F@H-H@F)@F)
lhs=float(np.trace(H@adj).real)
rhsHS=-0.5*float(np.linalg.norm(F@H-H@F,'fro')**2)
checks['hs_necessity_identity_error']=abs(lhs-rhsHS)
checks['hs_necessity_strict_negative']=lhs
checks['j_rung_bound']=j
checks['L']=L
checks['T']=T
checks['omega']=omega
checks['hopping_J']=J
checks['transverse_g']=g
checks['field_h']=h
checks['alpha']=alpha
checks['max_oscillator_control_norm_bound_per_rung']=abs(alpha*omega)+kappa
results={'metadata':{'python':platform.python_version(),'numpy':np.__version__,'method':'direct 64-dimensional Schr DOP853 + 4096-complex-dimensional GKSL DOP853','seed':20261117},'algebra':checks,'closed_and_noisy':out,'markov':markov}
assert checks['gauge_noise_noncommutator_norm']>1.9
assert checks['many_body_is_noncommuting']>1.9
assert checks['hamiltonian_noncommuting_time_norm']>1e-2
for key in ['logical_algebra_max','gauge_algebra_max','logical_gauge_commutators_max','energy_noise_commutators_max','local_gauge_holonomy_commutator','control_holonomy_endpoint','two_cycle_identity','hs_necessity_identity_error']:
    assert checks[key] < 1e-10,(key,checks[key])
for o in out.values():
    assert o['dressed_energy_error']<5e-8,o
    assert o['lab_vs_rotated_state_error']<5e-8,o
    assert o['logical_Zlogical0_error']<5e-8 and o['logical_Xlogical1_error']<5e-8,o
assert markov['energy_error']<5e-8
assert markov['Z_gauge_decay_error']<5e-8 and markov['X_gauge_decay_error']<5e-8
(HERE/'results'/'verification_r6.json').write_text(json.dumps(results,indent=2,default=float),encoding='utf8')
print(json.dumps({'STATUS':'PASS','algebra':checks,'closed_and_noisy':out,'markov':markov},indent=2,default=float))
