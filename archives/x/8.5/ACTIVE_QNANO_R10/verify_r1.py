"""Reproducible finite-model checks; no empirical or continuum-device inputs."""
import json, math, pathlib
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=pathlib.Path(__file__).resolve().parent
G=2*np.pi*0.5e9; V=2.; R=50.; C=30e-15; kappa=2*np.pi*10e6
M=np.pi/(2*G)
def pulse(t,T,M=M,V=V):
    x=t/T; a=M/T
    if not 0<a<V: raise ValueError('infeasible area')
    if a<=2*V/3: return 6*a*x*(1-x),6*a*(1-2*x)/T
    l=1.5*(T-M/V)
    if t<l:
        y=t/l; return V*(2*y-y*y),2*V*(1-y)/l
    if t>T-l:
        y=(T-t)/l; return V*(2*y-y*y),-2*V*(1-y)/l
    return V,0.
def energy(T,M=M,V=V):
    if M/T<=2*V/3: return 12*R*C*C*M*M/T**3
    l=1.5*(T-M/V); return 8*R*C*C*V*V/(3*l)
results={'parameters':{'G_rad_s_V':G,'V_cap':V,'R_ohm':R,'C_F':C,'kappa_rad_s':kappa,'area_V_s':M},'pulse_checks':[]}
for T in [0.30e-9,0.375e-9,0.50e-9,1e-9]:
    l=1.5*(T-M/V)
    pts=[l/T,1-l/T] if M/T>2*V/3 else None
    area=quad(lambda x:pulse(x*T,T)[0],0,1,points=pts,epsabs=1e-12)[0]*T
    E=quad(lambda x:(pulse(x*T,T)[1]*T)**2,0,1,points=pts,epsabs=1e-11)[0]*R*C*C/T
    U=solve_ivp(lambda x,y:T*(-kappa/2*y-1j*G*pulse(x*T,T)[0]*y[::-1]),[0,1],np.array([1+0j,0j]),rtol=2e-11,atol=1e-12,max_step=.005).y[:,-1]
    target=np.exp(-kappa*T); err=abs(abs(U[1])**2-target)
    assert abs(area/M-1)<1e-11 and abs(E/energy(T)-1)<1e-10 and err<1e-8
    results['pulse_checks'].append(dict(T_s=T,peak_V=pulse(T/2,T)[0],energy_J=energy(T),eta=target,area_relative_error=abs(area/M-1),energy_relative_error=abs(E/energy(T)-1),ODE_eta_absolute_error=err))
# A bounded-speed, equal-loss optimum with no endpoint constraints on g.
gmax=G*V; Topt=np.arctan(2*gmax/kappa)/gmax
etaopt=np.exp(-kappa*Topt)*np.sin(gmax*Topt)**2
num=minimize_scalar(lambda x:-np.exp(-kappa*x/gmax)*np.sin(x)**2,bounds=(0,np.pi/2),method='bounded',options={'xatol':1e-13})
assert abs(etaopt+num.fun)<1e-12
results['unconstrained_square_optimum']={'T_s':Topt,'eta':etaopt,'numeric_eta_error':abs(etaopt+num.fun)}
# Three-port unitary circulator and complete commutation identity.
P=np.roll(np.eye(3),1,axis=0); H=1j/2*(P-P.T); S=np.eye(3)-np.linalg.inv(.5*np.eye(3)+1j*H)
assert np.linalg.norm(S+P)<1e-13
results['circulator']={'target_error_fro':float(np.linalg.norm(S+P)),'unitarity_error_fro':float(np.linalg.norm(S.conj().T@S-np.eye(3)))}
rng=np.random.default_rng(327)
X=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)); h=(X+X.conj().T)/2
B=rng.normal(size=(4,3))+1j*rng.normal(size=(4,3)); A=-1j*h-B@B.conj().T/2
T=.8; K=expm(A*T)
Q=np.array([[quad(lambda s:(expm(A*s)@B@B.conj().T@expm(A.conj().T*s))[i,j].real,0,T)[0]+1j*quad(lambda s:(expm(A*s)@B@B.conj().T@expm(A.conj().T*s))[i,j].imag,0,T)[0] for j in range(4)] for i in range(4)])
err=float(np.linalg.norm(K@K.conj().T+Q-np.eye(4))); assert err<1e-10
results['commutator_identity_error_fro']=err
# Gaussian phase dephasing characteristic function, via deterministic quadrature.
sigma=.2; val=quad(lambda x:np.cos(sigma*x)*np.exp(-x*x/2)/np.sqrt(2*np.pi),-12,12,epsabs=1e-13)[0]
assert abs(val-np.exp(-sigma*sigma/2))<1e-12
results['gaussian_coherence']={'sigma_rad':sigma,'coherence':val,'qubit_average_fidelity':(2+val)/3}
# Independent RC minimizer: convex finite-difference quadratic program (SLSQP).
from scipy.optimize import minimize
results['discrete_RC_checks']=[]
for ratio in [.50,.85]:
    n=100; dx=1/n; w=ratio; vv=np.array([pulse(x,1,w,1.)[0] for x in np.linspace(0,1,n+1)])[1:-1]
    def obj(y): return np.sum(np.diff(np.r_[0.,y,0.])**2)/dx
    def jac(y): return (2/dx)*(2*y-np.r_[0.,y[:-1]]-np.r_[y[1:],0.])
    q=minimize(obj,vv,jac=jac,bounds=[(0,1)]*(n-1),constraints={'type':'eq','fun':lambda y:dx*np.sum(y)-w,'jac':lambda y:np.full(n-1,dx)},method='SLSQP',options={'ftol':1e-12,'maxiter':1000})
    exact=12*w*w if w<=2/3 else 8/(3*1.5*(1-w))
    assert q.success and abs(dx*q.x.sum()-w)<1e-10 and q.fun>=exact-1e-8 and q.fun/exact-1<.003
    results['discrete_RC_checks'].append({'normalized_area':w,'discrete_energy':q.fun,'continuum_energy':exact,'relative_gap':q.fun/exact-1,'constraint_residual':abs(dx*q.x.sum()-w)})
# Independent three-mode transducer scattering and mediator noise check.
ka,kb,gm=2.,3.,.4; ea,eb=.9,.8; ca=cb=10.
ga=np.sqrt(ca*ka*gm/4); gb=np.sqrt(cb*kb*gm/4)
h=np.array([[0,0,ga],[0,0,gb],[ga,gb,0]],complex)
D=np.diag([ka,kb,gm]); ports=np.diag(np.sqrt([ea*ka,eb*kb,gm]))
S=np.eye(3)-ports@np.linalg.inv(D/2+1j*h)@ports
actual=abs(S[1,0])**2; predicted=ea*eb*4*ca*cb/(1+ca+cb)**2
noise=abs(S[1,2])**2/actual
assert abs(actual-predicted)<1e-13 and abs(noise-1/(ea*ca))<1e-13
results['mediated_transducer']={'cooperativity_sum':ca+cb,'eta':actual,'eta_error':abs(actual-predicted),'input_referred_noise_per_mediator_occupation':noise}
# Plot model tradeoff, not physical measurement.
Tgrid=np.linspace(M/V*1.008,1.6e-9,450)
fig,ax=plt.subplots(figsize=(6.4,3.7)); ax.plot(Tgrid*1e9,[energy(t)*1e15 for t in Tgrid],label='Minimum net RC work',color='#22558b'); ax.set_yscale('log'); ax.set_xlabel('Transfer time (ns)'); ax.set_ylabel('Net RC work (fJ)',color='#22558b'); ax.tick_params(axis='y',labelcolor='#22558b'); ax.grid(alpha=.22)
ax2=ax.twinx(); ax2.plot(Tgrid*1e9,100*np.exp(-kappa*Tgrid),color='#a54a28'); ax2.set_ylabel('Single-photon transfer (%)',color='#a54a28'); ax2.tick_params(axis='y',labelcolor='#a54a28'); ax.axvline(1.5*M/V*1e9,ls='--',color='gray',lw=1); fig.tight_layout(); fig.savefig(ROOT/'pareto.pdf'); plt.close(fig)
fig,ax=plt.subplots(figsize=(6.4,3.2))
for T in [.30e-9,.50e-9,1e-9]:
    tt=np.linspace(0,T,501); ax.plot(tt*1e9,[pulse(t,T)[0] for t in tt],label=f'{T*1e9:.2f} ns')
ax.set(xlabel='Time (ns)',ylabel='Capacitor voltage (V)',ylim=(0,2.2)); ax.legend(frameon=False); ax.grid(alpha=.22); fig.tight_layout(); fig.savefig(ROOT/'pulses.pdf'); plt.close(fig)
(ROOT/'verification_r1.json').write_text(json.dumps(results,indent=2)+'\n'); print(json.dumps(results,indent=2))
