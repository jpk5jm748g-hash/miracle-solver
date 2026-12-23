"""Passive circuit tolerance, two-ion modes, conditional manufacturing and release budgets.
No professional solver or hardware calibration; floating-point model calculations only.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np, math, json, itertools, platform
from pathlib import Path
from scipy.constants import e,k,hbar,atomic_mass as amu,epsilon_0,pi
from scipy.linalg import expm,eigh
from scipy.optimize import brentq,minimize_scalar
from scipy.integrate import solve_ivp
from decimal import Decimal,localcontext,ROUND_CEILING
import scipy
P=Path(__file__).resolve().parents[1]; base=json.load(open(P/'data/v10_system.json')); F=30e6; O=2*pi*F
b=json.load(open(P/'data/v10_interfaces.json'))['fast_bias']
# Actual source-to-node circuit as in V10 deck, RF bus treated as AC source or
# shorted for the step. State (iL, v_notch, v_electrode) in A,V,V.
# iL'= (v_notch-r*iL)/L; v_notch'=((u-v_electrode-v_notch)/Rd-iL)/Cb
# v_electrode'=(u-v_electrode-v_notch)/(Rd*Ce).
def circuit(L,Cb,Q,Rd,Cc,Cn):
    r=O*L/Q; Ce=Cc+Cn
    A=np.array([[-r/L,1/L,0],[-1/Cb,-1/(Rd*Cb),-1/(Rd*Cb)],[0,-1/(Rd*Ce),-1/(Rd*Ce)]])*1e-9
    B=np.array([0,1/(Rd*Cb),1/(Rd*Ce)])*1e-9
    eq=np.linalg.solve(A,-B); assert np.allclose(eq,[0,0,1],atol=1e-9)
    poles,V=np.linalg.eig(A); assert max(poles.real)<0
    residues=V[2,:]*np.linalg.solve(V,-eq)
    # Exact step modal expression; bound with sum of magnitudes. (Floating poles.)
    env=lambda t: np.dot(abs(residues),np.exp(poles.real*t))
    settle=brentq(lambda t:env(t)-.01,0,1e5)
    T=np.linspace(0,2000,10001); resp=1+np.real(np.exp(T[:,None]*poles)@residues);idx=np.where(abs(resp-1)>.01)[0]; sampled=T[idx[-1]+1]
    zL=r+1j*O*L;Zb=Rd+1/(1/zL+1j*O*Cb);Zn=1/(1/Zb+1j*O*Cn);Zc=1/(1j*O*Cc);H=Zn/(Zn+Zc);Y=1/(Zn+Zc)
    return dict(L_H=L,Cb_F=Cb,Q=Q,Rd_ohm=Rd,Cc_F=Cc,Cn_F=Cn,settling_envelope_ns=float(settle),sampled_settling_ns=float(sampled),max_real_pole_per_ns=float(max(poles.real)),RF_transfer_abs=abs(H),RF_phase_deg=float(np.angle(H,deg=True)),RF_bias_loss_at_50V_W=float(50**2/2*(1/Zb).real),input_Y_real_S=Y.real,input_Y_imag_S=Y.imag)
nom=(b['L_H'],b['C_notch_F'],b['Q_L'],b['R_driver_ohm'],b['C_couple_F'],b['C_node_F']);nominal=circuit(*nom)
rows=[circuit(*vals) for vals in itertools.product([nom[0]*.95,nom[0]*1.05],[nom[1]-.5e-12,nom[1]+.5e-12],[40.,120.],[.95*nom[3],1.05*nom[3]],[.95*nom[4],1.05*nom[4]],[4e-12,6e-12])]
# independent direct ODE check nominal
L,Cb,Q,Rd,Cc,Cn=nom;r=O*L/Q;Ce=Cc+Cn
A=np.array([[-r/L,1/L,0],[-1/Cb,-1/(Rd*Cb),-1/(Rd*Cb)],[0,-1/(Rd*Ce),-1/(Rd*Ce)]])*1e-9; B=np.array([0,1/(Rd*Cb),1/(Rd*Ce)])*1e-9
sol=solve_ivp(lambda t,y:A@y+B,[0,2000],np.zeros(3),rtol=1e-11,atol=1e-13,t_eval=np.linspace(0,2000,10001),method='Radau'); assert sol.success
# compare direct ODE to matrix exponential at representative times
err=max(abs(sol.y[2,i]-(1-(expm(A*sol.t[i])@np.array([0,0,1.]))[2])) for i in range(0,len(sol.t),100))
# Complete differential tank example with 4 fast, 2 slow branch nodes per bus.
# Total electrode-referred capacitance not an independently additive part.
Yf=complex(nominal['input_Y_real_S'],nominal['input_Y_imag_S']);Yslow=1/(1/(1e6**-1+1j*O*5e-12)+1/(1j*O*100e-12));Ybranches=(4*Yf+2*Yslow)/2 # differential load
# Each bus has six nodes; equal opposite voltages imply differential Y=Ybus/2.
Cbranch=Ybranches.imag/O;Gbranch=Ybranches.real; Ctotal=30e-12; Ytot=Gbranch+1j*O*Ctotal
Z=1/Ytot;Ltune=-Z.imag/O
# V10 100 V bus vs electrode distinction: equal node gains only nominal approximation.
Vbus=100/nominal['RF_transfer_abs'];actualP=Vbus**2/2*Gbranch;I=abs(Ytot)*Vbus/math.sqrt(2);Rbudget=base['rf']['loss_W']/I**2-Z.real;Pbranch=actualP
# Two-ion normal-mode analysis, shared static axial stiffness, mass-dependent radial pseudopotential.
m=np.array([3.022926,9.012182])*amu; K=m[0]*(2*pi*base['trap']['H3+']['axial_Hz'])**2;d=(2*e**2/(4*pi*epsilon_0*K))**(1/3)
q=np.array([base['trap']['H3+']['q'],base['trap']['H3+']['q']*m[0]/m[1]]);a=np.array([base['trap']['H3+']['a'],base['trap']['H3+']['a']*m[0]/m[1]])
# secular approximation, not exact coupled Floquet.
wr=O/2*np.sqrt(a+q*q/2); assert np.all(wr>0)
W=np.diag(1/np.sqrt(m)); Aax=W@(K*np.array([[2.,-1.],[-1.,2.]]))@W; Ar=W@(np.diag(m*wr**2)-K/2*np.array([[1.,-1.],[-1.,1.]]))@W
wa,Ua=eigh(Aax);wr2,Ur=eigh(Ar);assert min(wa)>0 and min(wr2)>0
wa=np.sqrt(wa);wr2=np.sqrt(wr2)
# Coupled linear transverse full RF Floquet in mass-weighted coordinates, dimensionless phase.
Kc= W@(K/2*np.array([[1.,-1.],[-1.,1.]]))@W/O**2
J=np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
rfm=[]
for sign in (-1,1):
    def rhs(th,y):
        G=np.diag(a/4+sign*q/2*np.cos(th))-Kc
        A=np.block([[np.zeros((2,2)),np.eye(2)],[-G,np.zeros((2,2))]])
        return (A@y.reshape(4,4)).ravel()
    solm=solve_ivp(rhs,(0,2*pi),np.eye(4).ravel(),rtol=2e-12,atol=2e-14,method='DOP853');M=solm.y[:,-1].reshape(4,4);ev=np.linalg.eigvals(M)
    rfm.append(dict(sign=sign,eigenvalues=[[float(x.real),float(x.imag)] for x in ev],max_modulus_deviation=float(max(abs(abs(ev)-1))),symplectic_error=float(np.linalg.norm(M.T@J@M-J)),positive_angle_modes_Hz=sorted(float(np.angle(x)*F/(2*pi)) for x in ev if x.imag>0)))
qerr=1e-6;alpha=math.sqrt(-math.log(4*qerr*(1-qerr)));tread=100e-6
rows_mode=[]
for i,w in enumerate(wa):
    xzp=abs(Ua[0,i])*math.sqrt(hbar/(2*m[0]*w));force=2*hbar*alpha/(xzp*tread)
    rows_mode.append(dict(mode=i+1,frequency_Hz=w/(2*pi),participation_H3=float(abs(Ua[0,i])),participation_Be=float(abs(Ua[1,i])),nbar_at_15K=1/math.expm1(hbar*w/(k*15)),T_for_nbar_0p01_K=hbar*w/(k*math.log(101)),x_zpf_H3_m=xzp,ideal_force_difference_N=force))
# collision-free-readout budget with He Langevin coefficient; isothermal lumped gas conductance.
kL=2*pi*math.sqrt(e*e/(4*pi*epsilon_0)*.205e-30/(m[0]*(4.002603*amu)/(m[0]+4.002603*amu)))
gas=[]
for t in (100e-6,1e-3,10e-3):
    for eps in (1e-4,1e-6):
        nmax=-math.log1p(-eps)/(kL*t);ratio=nmax/6e18; C=.005*ratio/(1-ratio)
        gas.append(dict(readout_time_s=t,collision_budget=eps,n_B_max_m3=nmax,ratio_B_A=ratio,conductance_max_m3_s=C,collision_free_A=math.exp(-6e18*kL*t)))
# Uniform comparison for arbitrary time-varying rates within declared boxes.
# state order A (feed), B (hot), G (target), W (other), L (loss).
# Rates in s^-1 are illustrative, NOT uncertainty intervals from experiments.
rr={(0,1):(150,250),(0,4):(.1,.1),(1,2):(25,225),(1,3):(5,125),(1,4):(.05,.5),(2,3):(.01,.2),(2,4):(.0125,.125),(3,2):(1,10),(3,4):(.0125,.125)}
L=np.zeros((5,5));U=L.copy()
for (i,j),(lo,hi) in rr.items():L[j,i]=lo;U[j,i]=hi;L[i,i]-=hi;U[i,i]-=lo
p0=np.array([1.,0,0,0,0]); # do not include loss as a target; L substochastic
pl=lambda t:float((expm(L*t)@p0)[2]); pu=lambda t:min(1.,float((expm(U*t)@p0)[2]));
# Added separate qualification / transfer / storage overhead (synthetic 10 ms).
overhead=.030;opt=minimize_scalar(lambda t:-pl(t)/(overhead+t),bounds=(.001,.4),method='bounded');t=float(opt.x);p=pl(t)
# Independent stage calibration is not assumed: each lower bound is conditional on prior success.
contract=dict(p_target_lower=p,accept_good_lower=.99,transfer_lower=.95,postaccept_damage_upper=1e-4,false_accept_upper=1e-5)
Y=p*.99*.95*(1-1e-4); bad=(1-p)*1e-5+1e-4; purity=Y/(Y+bad); rate=Y/(t+overhead)
# Actual collision tube results cannot be multiplied into synthetic kinetic rates without a joint model.
with localcontext() as ctx:
    ctx.prec=70; counts=[]
    for s in ['0.01','0.0001','0.000001','1e-12','1e-18']:
        d0=Decimal(s); N=(Decimal('.05').ln()/(1-d0).ln()).to_integral_value(rounding=ROUND_CEILING);counts.append(dict(failure_bound=s,independent_zero_failure_trials=int(N)))
# Wall budget carried from V10, with explicit added assumed service burden.
wall=53.33299138210183+10.;carnot=15/(300-15);Pmin=.05252266070088261/carnot
out=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),circuit=dict(nominal=nominal,corners=rows,corner_minmax={k:[min(x[k] for x in rows),max(x[k] for x in rows)] for k in ('settling_envelope_ns','sampled_settling_ns','RF_transfer_abs','RF_phase_deg','RF_bias_loss_at_50V_W')},direct_ODE_matrix_exp_error=float(err),tank_example=dict(effective_branch_C_F=Cbranch,effective_branch_G_S=Gbranch,residual_C_F=Ctotal-Cbranch,retune_L_H=Ltune,series_loss_budget_ohm=Rbudget,RF_bus_peak_for_50V_node=Vbus/2,branch_total_W_at_bus_peak=actualP)),two_ion=dict(spacing_m=d,axial_modes=rows_mode,radial_modes_Hz=(wr2/(2*pi)).tolist(),coupled_linear_RF_floquet=rfm,q=q.tolist(),ideal_helstrom_alpha=alpha,readout_time_s=tread,scope='Secular harmonic two-ion modes; ideal coherent-state discrimination, not H3+ state selectivity or actual optical readout.'),gas=gas,process=dict(rate_boxes={f'{i}->{j}':list(v) for (i,j),v in rr.items()},lower_generator=L.tolist(),upper_generator=U.tolist(),rows=[dict(t_s=t0,p_lower=pl(t0),p_upper=pu(t0)) for t0 in [.005,.01,.02,.05,.1,.2,.5,1]],opt_sampled_t_s=t,overhead_s=overhead,contract=contract,good_output_lower=Y,bad_output_upper=bad,precision_lower=purity,good_output_rate_lower_s=rate,wall_budget_W=wall,energy_J_per_good_upper_if_budget_and_cycle_hold=wall/rate,carnot_cold_load_minimum_W=Pmin,qualification_trial_counts=counts,scope='Synthetic rate boxes and conditional release contracts; numeric optimization, no actual delivered yield or calibrated rates. No collision-model multiplication.'))
(P/'data/v11_interfaces.json').write_text(json.dumps(out,indent=2));print(json.dumps({**out,'circuit':{k:v for k,v in out['circuit'].items() if k!='corners'}},indent=2))
