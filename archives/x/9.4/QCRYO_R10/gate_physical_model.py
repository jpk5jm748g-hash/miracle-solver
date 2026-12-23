#!/usr/bin/env python3
"""Two capacitively coupled three-level Duffing oscillators with prescribed switched exchange.
This is a driven quantum Hamiltonian model, not a calibrated tunable-coupler circuit.
"""
import numpy as np, json
from scipy.integrate import solve_ivp, trapezoid
from scipy.optimize import least_squares
from pathlib import Path
P=Path(__file__).resolve().parent
# Time ns; angular GHz = rad/ns. Resonance |11> <-> |20> when delta=0.25 GHz.
alpha=-2*np.pi*.25
# States in one- and two-excitation sectors: |10>,|01>; |20>,|11>,|02>.
# Constant detuning throughout pulse, local phase corrected by virtual Z.
def evol(t,gMHz,detMHz,shape,tol=2e-10):
    delta=2*np.pi*detMHz*1e-3;g=2*np.pi*gMHz*1e-3
    Hd1=np.diag([delta,0.]);Hd2=np.diag([2*delta+alpha,delta,alpha]);X1=np.array([[0,1],[1,0.]]);X2=np.array([[0,np.sqrt(2),0],[np.sqrt(2),0,np.sqrt(2)],[0,np.sqrt(2),0]])
    # sin^2 envelope and optional sin^4 term (nonnegative if shape>=-1).
    def rhs(x,v):
        z=np.sin(np.pi*x)**2;gg=g*z*(1+shape*z)
        return -1j*t*np.r_[((Hd1+gg*X1)@v[:4].reshape(2,2)).ravel(),(Hd2+gg*X2)@v[4:]]
    init=np.r_[np.eye(2).ravel(),[0.,1.,0.]].astype(complex)
    v=solve_ivp(rhs,[0,1],init,rtol=tol,atol=tol/50,method='DOP853').y[:,-1];U1=v[:4].reshape(2,2);u=v[4:]
    p10=np.exp(-1j*np.angle(U1[0,0]));p01=np.exp(-1j*np.angle(U1[1,1]));u11=p10*p01*u[1]
    # Norm of corrected isometry minus target, block diagonal in excitation number.
    U1=np.diag([p10,p01])@U1; err1=np.linalg.norm(U1-np.eye(2),2);err2=np.sqrt(abs(u[0])**2+abs(u[2])**2+abs(u11+1)**2)
    # Real residual for optimization. Absolute leaked phase is not relevant to its norm.
    r=np.r_[U1[0,1],U1[1,0],u[0],u[2],u11+1];return np.r_[r.real,r.imag],dict(t_ns=t,g_peak_parameter_MHz=gMHz,detuning_MHz=detMHz,shape=shape,coherent_isometry_norm=float(max(err1,err2)),single_exchange_probability=float(max(abs(U1[0,1])**2,abs(U1[1,0])**2)),leakage_11=float(abs(u[0])**2+abs(u[2])**2),cz_phase_error_rad=float(np.angle(-u11)))
# Optimize with a fixed duration 60 ns for control bandwidth; detuning and two smooth shape parameters.
# Choose initial peak g so sqrt(2)*integral g dt = pi.
best=None
for t in [40,50,60,80]:
    x0=[1000/(np.sqrt(2)*t),250.,0.]
    fit=least_squares(lambda x:evol(t,*x,tol=2e-8)[0],x0,bounds=([1,235,-.8],[60,265,2.]),xtol=3e-9,ftol=3e-9,gtol=3e-9,max_nfev=90)
    r,v=evol(t,*fit.x,tol=2e-11);v['optimization_residual_norm']=float(np.linalg.norm(r));v['function_evaluations']=fit.nfev
    # General qutrit CPTP dissipator norm bound, using ||a||^2=2 and ||n-I||=1.
    # Tphi=150us retained, local down+up <= 334.1 /s in target bath.
    v['markov_half_diamond_upper']=2*t*1e-9*(2*334.1+2/150e-6)
    v['model_half_diamond_upper_estimate']=v['coherent_isometry_norm']+v['markov_half_diamond_upper']
    fine=evol(t,*fit.x,tol=2e-13)[1];v['coherent_norm_solver_change']=abs(v['coherent_isometry_norm']-fine['coherent_isometry_norm'])
    print(v,flush=True)
    if best is None or v['model_half_diamond_upper_estimate']<best['model_half_diamond_upper_estimate']:best=v
(P/'physical_gate.json').write_text(json.dumps(best,indent=2))
