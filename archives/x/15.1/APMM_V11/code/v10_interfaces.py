"""Independent gate basis, bias-tee transient, spectroscopy and spin reference calculations."""
from pathlib import Path
import json, math, numpy as np
from scipy.constants import e,k,atomic_mass as amu,c,epsilon_0,pi
from scipy.signal import TransferFunction,step
from scipy.integrate import solve_ivp
from v10_field import relax
P=Path(__file__).resolve().parents[1]; f=30e6; w=2*pi*f
j=json.loads((P/'data/v10_system.json').read_text()); dat=np.load(P/'data/v10_field.npz'); x=dat['x_mm'];z=dat['z_mm']; h=x[1];even=dat['dc'];X,Y,Z=np.meshgrid(x,x,z,indexing='ij');rr=np.hypot(X,Y)
active=(Z<=1.875)|((Z>=2.125)&(Z<=3.75)); rods=(((X-1.61)**2+Y**2<=.86**2)|((Y-1.61)**2+X**2<=.86**2))&active
ring=(rr>=2.5)&(rr<=4.5)&(abs(Z-4.5)<=.25+1e-12); fixed=rods|ring; fixed[-1,:,:]=True;fixed[:,-1,:]=True;fixed[:,:,-1]=True;fixed[:,:,0]=True
odd=np.zeros_like(even); odd[ring|(rods&(Z>=2.125))]=1; odd[:,:,0]=0
it,upd=relax(odd,fixed); assert upd<1e-9
zz=np.r_[-z[:0:-1],z]; ep=np.r_[even[0,0,:0:-1],even[0,0,:]]; op=np.r_[-odd[0,0,:0:-1],odd[0,0,:]]; left=(ep-op)/2; right=(ep+op)/2
np.savez_compressed(P/'data/v10_gate.npz',z_mm=zz,left=left,right=right)
# Static independent-gate axial basis. No gas, exact axis, no switching or external extraction optics.
gate=[]
for vl,vr in [(5,5),(0,5),(5,0),(5,-2)]:
    v=vl*left+vr*right
    gate.append(dict(left_V=vl,right_V=vr,center_V=float(v[len(z)-1]),left_barrier_eV=float(max(v[zz<=0])-v[len(z)-1]),right_barrier_eV=float(max(v[zz>=0])-v[len(z)-1]),center_E_V_m=float(-np.gradient(v,zz*1e-3)[len(z)-1])))
# Axial release from rest after right bias changes to -2 V; solve field interpolation on axis.
v=5*left-2*right; E=-np.gradient(v,zz*1e-3);mass=3.022926*amu
def dyn(t,y):return [y[1],e*np.interp(y[0]*1e3,zz,E)/mass]
def event(t,y):return y[0]-3.75e-3
event.terminal=True;event.direction=1
sol=solve_ivp(dyn,[0,30e-6],[0.,0.],events=event,max_step=2e-9,rtol=1e-9,atol=1e-10)
release=dict(reached_3p75mm=bool(len(sol.t_events[0])),time_s=float(sol.t[-1]),position_m=float(sol.y[0,-1]),kinetic_eV=float(mass*sol.y[1,-1]**2/(2*e)),warning='instantaneous change, axial point particle, no actual loading/release switching trajectory')
# Redesigned fast end-segment bias tee. R_d + parallel resonator (L+r) || C_b, RF coupled via C_c.
L=4.7e-6;QL=80.;r=w*L/QL;Cb=1/(w*w*L);Cc=100e-12;Cn=5e-12;Ce=Cc+Cn;Rd=410.
# dimensionless Laplace variable p = s*1ns, for polynomial conditioning.
u=1e-9; D=np.array([1.,Cb*r/u,Cb*L/u**2]); N=np.array([r,L/u]); Z=np.polynomial.polynomial.polyadd(Rd*D,N); den=np.polynomial.polynomial.polyadd(D,np.r_[0.,Ce/u*Z]);
T=np.linspace(0,2000,10001);T,y=step(TransferFunction(D[::-1],den[::-1]),T=T)
idx=np.where(abs(y-1)>.01)[0];settle=float(T[idx[-1]+1]*u) if len(idx) and idx[-1]+1<len(T) else None
zL=r+1j*w*L;znotch=1/(1/zL+1j*w*Cb);zb=Rd+znotch;zc=1/(1j*w*Cc);zn=1/(1j*w*Cn+1/zb);H=zn/(zc+zn);leak_W=(50/math.sqrt(2))**2*(1/zb).real
bias=dict(L_H=L,C_notch_F=Cb,Q_L=QL,r_L_ohm=r,R_driver_ohm=Rd,C_couple_F=Cc,C_node_F=Cn,RF_transfer_abs=abs(H),RF_transfer_phase_deg=np.angle(H,deg=True),RF_bus_peak_V_for_50V_node=50/abs(H),bias_branch_RF_loss_W=leak_W,gate_step_1pct_settle_s=settle,gate_step_overshoot=max(0.,float(y.max()-1)),poles_per_ns=np.roots(den[::-1]).tolist() if np.isrealobj(np.roots(den[::-1])) else [[p.real,p.imag] for p in np.roots(den[::-1])],gate_step_last=float(y[-1]))
# RF tank sensitivity and retuning. The loaded Q assumption must include all bias loss.
C=30e-12;Lmain=j['rf']['L_H'];Rm=j['rf']['Rseries_ohm'];
# series current for fixed source, output voltage ratio to nominal.
source=j['rf']['Irms_A']*Rm
retune=[]
for ratio in [.9,.98,1,1.02,1.1]:
    c0=C*ratio;vout=source/abs(Rm+1j*(w*Lmain-1/(w*c0)))/(w*c0)*math.sqrt(2)
    retune.append(dict(C_ratio=ratio,unretuned_Vdiff_peak=vout,required_L_H=1/(w*w*c0)))
# Diagnostic references; linewidth not a state-detection error.
nu_p=2726.22001;nu_o=2725.89835;lam=1/(nu_p*100);waist=50e-6;Popt=.001
spin=[dict(T_K=T,p_para=1/(1+2*math.exp(-32.86/T))) for T in [15,10,4,2.5,2]]
Treq=32.86/math.log(2*(1-1e-6)/1e-6)
optics=dict(para_line_cm=nu_p,ortho_line_cm=nu_o,lambda_para_m=lam,delta_Hz=(nu_p-nu_o)*100*c,thermal_Doppler_FWHM_Hz=2*math.sqrt(2*math.log(2))*nu_p*100*math.sqrt(k*15/mass),gaussian_waist_m=waist,rayleigh_m=pi*waist**2/lam,nominal_power_W=Popt,peak_intensity_W_m2=2*Popt/(pi*waist**2))
# Isolated point-charge estimate, not full shield/opening model.
fr=j['trap']['H3+']['radial_Hz'];Ef=e/(4*pi*epsilon_0*.02**2);array=dict(neighbor_field_V_m=Ef,static_displacement_m=e*Ef/(mass*(2*pi*fr)**2),four_by_four_pitch_mm=20,panel_mm=80,aperture_EM_crosstalk='not simulated')
out=dict(odd_solver_iterations=it,odd_solver_update=upd,gate_cases=gate,axial_release=release,fast_bias=bias,tank_detune=retune,spin_equilibrium=spin,T_for_1e_minus6_equilibrium_K=Treq,optics=optics,array=array)
(P/'data/v10_interfaces.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
