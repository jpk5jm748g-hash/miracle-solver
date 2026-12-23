"""V13 local reduced-order digital twin. NumPy/SciPy only. No external specialist solver.
All device dimensions, kinetics, source coupling and controller coefficients are assumptions.
The EOS and single radical proton hyperfine input are inherited. No safety/physical yield certification.
"""
from pathlib import Path
import json, math, platform, sys, time
from math import pi, comb
import numpy as np
import scipy
from scipy.special import ellipk, ellipe, i0
from scipy.integrate import solve_ivp
from scipy.constants import mu_0, h, c as c0, Avogadro, R as Rgas
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
d=json.loads((ROOT/'data/design_v13.json').read_text()); g=d['geometry']; co=d['coil']; ac=d['acoustic']; op=d['optical']; ch=d['chemistry']; th=d['thermal']
prop=json.loads((ROOT/'results/github_eos_v9.json').read_text())['records'][-1]['properties']
rho=prop['D']; cs=prop['A']; mu=prop['V']; cp=prop['Cpmass']; sig=prop['surface_tension']; pv=prop['vapor_pressure']; T0=d['solvent']['T_K']; p0=d['solvent']['P_Pa']
Rt=g['major_radius_m']; a=g['lumen_radius_m']; length=2*pi*Rt; area=pi*a*a; vol=length*area; flow=g['flow_m3_s']; vel=flow/area; duration=d['simulation']['duration_s']; initial=ch['initial_parent_mol_m3']*vol
Eph=h*c0/op['wavelength_m']*Avogadro
# Straight-pipe baseline, not bend/fitting/head qualification.
dp=8*mu*length*flow/(pi*a**4); pump_mech=dp*flow
geo=dict(length_m=length,area_m2=area,volume_mL=vol*1e6,flow_mL_min=flow*6e7,velocity_m_s=vel,reynolds=rho*vel*2*a/mu,dean=rho*vel*2*a/mu*np.sqrt(a/Rt),residence_s=vol/flow,straight_pipe_dp_Pa=dp,straight_pipe_pump_mechanical_W=pump_mech,initial_parent_mol=initial,photon_J_mol=Eph)
print('GEOMETRY',geo,flush=True)
# Filament winding positions; self term approximate for circular conductor and low-frequency uniform current.
pitch=co['pitch_m']; rad=co['mean_radius_m']+(np.arange(co['turns_radial'])-(co['turns_radial']-1)/2)*pitch; az=(np.arange(co['turns_axial'])-(co['turns_axial']-1)/2)*pitch
turns=np.array([(r,z+z0) for z0 in [-co['center_separation_m']/2,co['center_separation_m']/2] for r in rad for z in az]); tr,tz=turns.T
wire_r=np.sqrt(co['copper_area_m2']/pi); wire_len=float(np.sum(2*pi*tr)); R293=co['resistivity_293_ohm_m']*wire_len/co['copper_area_m2']; Ccoil=wire_len*co['copper_area_m2']*co['copper_density_kg_m3']*co['copper_cp_J_kg_K']
rr=tr[:,None]; rs=tr[None,:]; dz=tz[:,None]-tz[None,:]; m=4*rr*rs/((rr+rs)**2+dz**2); np.fill_diagonal(m,0.5); k=np.sqrt(m); M=mu_0*np.sqrt(rr*rs)*((2/k-k)*ellipk(m)-2*ellipe(m)/k); np.fill_diagonal(M,mu_0*tr*(np.log(8*tr/wire_r)-1.75)); L=float(M.sum()); assert L>0

def field(r,z):
 r=np.asarray(r)[...,None]; z=np.asarray(z)[...,None]-tz
 D=(tr+r)**2+z*z; q=(tr-r)**2+z*z; m=4*tr*r/D; K=ellipk(m); E=ellipe(m); pref=mu_0/(2*pi*np.sqrt(D)); Bz=np.sum(pref*(K+(tr*tr-r*r-z*z)*E/q),axis=-1); safe=np.where(r==0,1,r); Br=np.sum(pref*z/safe*(-K+(tr*tr+r*r+z*z)*E/q),axis=-1); Br=np.where(np.squeeze(r,axis=-1)==0,0,Br); return Br,Bz
# Independent Biot-Savart angle quadrature, unit current.
def direct(r,z,n):
 t=np.arange(n)*2*pi/n; C=np.cos(t); S=np.sin(t); delta=np.stack([r-tr[:,None]*C, -tr[:,None]*S, np.broadcast_to((z-tz)[:,None],(len(tr),n))],axis=-1); dl=np.stack([-tr[:,None]*S,tr[:,None]*C,np.zeros((len(tr),n))],axis=-1); return (mu_0/(4*pi)*(2*pi/n)*np.sum(np.cross(dl,delta)/np.linalg.norm(delta,axis=-1)[...,None]**3,axis=(0,1)))
B0=float(field(0.,0.)[1]); Bc=float(field(Rt,0.)[1]); test_points=[(0,0),(Rt,0),(Rt-a,0),(Rt+a,0),(Rt,a)]; field_err=max(np.linalg.norm(np.array([*field(r,z)[:1],0,field(r,z)[1]])-direct(r,z,512)) for r,z in test_points)
# Cross-section polar samples; area-uniform by sqrt radius. Include sampled boundary, not certified continuous extrema.
rq=np.sqrt(np.linspace(0,1,21)); theta=np.linspace(0,2*pi,181)[:-1]; dx=(a*rq[:,None]*np.cos(theta)).ravel(); zz=(a*rq[:,None]*np.sin(theta)).ravel(); br,bz=field(Rt+dx,zz); mag=np.hypot(br,bz)
coil=dict(turns=int(len(tr)),wire_length_m=wire_len,R293_ohm=R293,L_H_approx=L,C_J_K=Ccoil,axis_B_T_A=B0,ring_center_B_T_A=Bc,sampled_min_B_T_A=float(mag.min()),sampled_max_B_T_A=float(mag.max()),direct_quadrature_max_abs_T_A=float(field_err))
print('COIL',coil,flush=True)
# Current loop: exact zero-order-hold RL update with resistivity frozen each step; independent ideal permissives.
Tamb=co['ambient_K']; UAc=co['thermal_conductance_W_K']; alpha=co['temperature_coefficient_K']; dt=d['simulation']['electrical_dt_s']; kp=3.; ki=80.
def Rcoil(T):return R293*(1+alpha*(T-293.15))
def ctrl(fault,step=dt):
 I=0.; T=Tamb; integ=0.; latch=False; ts=[]; peak=0.; Ebus=0.; Eheat=0.; Eout=0.; trip=None; post=None
 for j in range(round(5/step)):
  t=j*step; target=co['reference_current_A'] if t>=.1 else 0.; sense=0. if fault=='stuck_feedback' and t>=2 else I; violation=(fault in ('flow_loss','external_thermal_trip','gas_alarm') and t>=2) or I>=1.90 or T>=co['trip_temperature_K']
  if violation and not latch: latch=True;trip=t
  err=target-sense; raw=Rcoil(T)*target+kp*err+integ; V=float(np.clip(raw,0,co['bus_V'])) if not latch else 0.
  if not latch and (0<raw<co['bus_V'] or (raw>=co['bus_V'] and err<0) or (raw<=0 and err>0)):integ+=ki*err*step
  r=Rcoil(T); rate=r/L; isat=V/r; delta=I-isat; em=-np.expm1(-rate*step); i1=I-delta*em; intI=isat*step+delta*em/rate; intI2=isat**2*step+2*isat*delta*em/rate+delta**2*(-np.expm1(-2*rate*step))/(2*rate); joule=r*intI2; out=UAc*(T-Tamb)*step; T+=(joule-out)/Ccoil; Ebus+=V*intI; Eheat+=joule; Eout+=out; I=i1; peak=max(peak,I)
  if trip is not None and t>=trip+.1 and post is None:post=I
  if j%max(1,round(.01/step))==0:ts.append([t+step,I,T,V,int(latch)])
 residual=Ebus-Eheat-.5*L*I*I
 return dict(fault=fault,peak_current_A=peak,final_current_A=I,trip_s=trip,current_after_0p1s_A=post,max_T_K=T,energy_residual_J=residual,thermal_residual_J=Eheat-Eout-Ccoil*(T-Tamb),trace=ts)
controls=[ctrl(f) for f in ['none','flow_loss','external_thermal_trip','gas_alarm','stuck_feedback']]; refined=ctrl('stuck_feedback',dt/2)
# Constant-current thermal solution over batch, precharged initial condition. Heat sink assumed.
def coil_batch(I):
 r0=Rcoil(Tamb); u=UAc-I**2*R293*alpha; assert u>0
 tau=Ccoil/u; theta=I**2*r0/u; delta=theta*(-np.expm1(-duration/tau)); integT=theta*(duration-tau*(-np.expm1(-duration/tau))); E=I**2*(r0*duration+R293*alpha*integT)
 return dict(I_A=I,final_T_K=Tamb+delta,joule_J=E,sink_J=UAc*integT,thermal_residual_J=E-UAc*integT-Ccoil*delta,magnetic_storage_J=.5*L*I*I)
# 1D periodic linear acoustic phasor. Source is acceleration with zero spatial mean; linear damping is assumed.
w=2*pi*ac['frequency_Hz']; damp=ac['velocity_damping_s_inv']
def acoustic_basis(n):
 x=np.arange(n)/n; wave=2*pi*np.fft.fftfreq(n,length/n); u=[]; p=[]; f=[]
 for center in ac['source_centers_turns']:
  # Periodic Gaussian obtained by a wrapped sum, not a discontinuous nearest-image approximation.
  shape=sum(np.exp(-.5*((x-center+j)/ac['source_width_turns'])**2) for j in [-2,-1,0,1,2]);shape-=shape.mean();F=np.fft.fft(shape); U=F/(damp+1j*(w-cs**2*wave**2/w)); P=-rho*cs**2*wave/w*U
  # Remove Nyquist derivative mode (negligible at these resolutions).
  U[n//2]=P[n//2]=F[n//2]=0;u.append(np.fft.ifft(U));p.append(np.fft.ifft(P));f.append(np.fft.ifft(F))
 return np.array(p),np.array(u),np.array(f),wave
P,U,F,wave=acoustic_basis(1024)
def search_phase(count):
 best=(-1,None)
 for i in range(count):
  phase1=2*pi*i/count
  for j in range(count):
   phase2=2*pi*j/count; v=P[0]+np.exp(1j*phase1)*P[1]+np.exp(1j*phase2)*P[2]; a2=abs(v)**2;score=float(a2.mean()/a2.max());
   if score>best[0]:best=(score,(0.,phase1,phase2))
 return best
phase16=search_phase(16);phase32=search_phase(32); phases=phase32[1]
def acoustic(n):
 P,U,F,wave=acoustic_basis(n); ph=np.exp(1j*np.array(phases)); p=ph@P;u=ph@U;f=ph@F; scale=np.sqrt(2)*ac['peak_local_rms_pressure_Pa']/np.max(abs(p));p*=scale;u*=scale;f*=scale; dds=lambda y:np.fft.ifft(1j*wave*np.fft.fft(y)); res1=np.max(abs(1j*w*p+rho*cs**2*dds(u)));res2=np.max(abs((1j*w+damp)*u+dds(p)/rho-f));power=.5*rho*vol*damp*np.mean(abs(u)**2);inputpower=.5*rho*vol*np.mean(np.real(f*np.conj(u))); return dict(p=p,u=u,source=f,pressure_rms_max_Pa=float(max(abs(p))/np.sqrt(2)),pressure_rms_spatial_Pa=float(np.sqrt(np.mean(abs(p)**2)/2)),fluid_dissipation_W=float(power),work_W=float(inputpower),power_residual_W=float(inputpower-power),continuity_rel_residual=float(res1/(w*max(abs(p)))),momentum_rel_residual=float(res2/max(abs(f))),source_scale_m_s2=float(scale))
ac1024=acoustic(1024);ac2048=acoustic(2048);acout={k:v for k,v in ac2048.items() if np.isscalar(v)};acout.update(phase16_score=phase16[0],phase32_score=phase32[0],phase_rad=phases,grid_pressure_difference_Pa=float(max(abs(ac1024['p']-ac2048['p'][::2]))),transverse_ka=w*a/cs,assumed_damping_s_inv=damp)
print('ACOUSTIC',acout,flush=True)
# Nonlinear isothermal RP test, isolated 5 um bubble, pressure amplitude bounded by reference field.
R0=ac['initial_bubble_radius_m']; pg0=p0-pv+2*sig/R0; w0=np.sqrt((3*pg0-2*sig/R0)/(rho*R0**2)); x0=1.;pamp=np.sqrt(2)*ac['peak_local_rms_pressure_Pa'];
def bubble(freq,amp,rtol):
 ww=2*pi*freq; ratio=ww/w0; t_end=20*2*pi/ratio
 def fun(t,y):
  x,v,wi,di=y; pres=amp*np.cos(ratio*t); accel=((pg0*x**-3+pv-p0-2*sig/(R0*x)-4*mu*w0*v/x-pres)/(rho*R0**2*w0**2)-1.5*v*v)/x
  # dimensional cumulative work/dissipation divided by E_scale for conditioning
  E0=4*pi*R0**3*p0
  return [v,accel,-pres*x*x*v/p0,4*mu*w0*x*v*v/p0]
 sol=solve_ivp(fun,(0,t_end),[1,0,0,0],method='DOP853',rtol=rtol,atol=rtol*0.01,max_step=.7)
 assert sol.success and min(sol.y[0])>0
 x,v,wi,di=sol.y; energy=.5*rho*R0**2*w0**2/p0*x**3*v*v+(p0-pv)/(3*p0)*(x**3-1)+sig/(p0*R0)*(x*x-1)-pg0/p0*np.log(x); err=float(max(abs(energy-wi+di))); tail=sol.t>t_end-4*2*pi/ratio
 return dict(frequency_Hz=freq,peak_Pa=amp,min_R_um=float(min(x)*R0*1e6),max_R_um=float(max(x)*R0*1e6),last4cycle_amplitude_um=float((max(x[tail])-min(x[tail]))/2*R0*1e6),steps=len(sol.t),energy_normalized_max_residual=err,viscous_J=float(di[-1]*4*pi*R0**3*p0))
bub=[bubble(ac['frequency_Hz'],pamp,1e-9),bubble(ac['frequency_Hz'],pamp,1e-11),bubble(w0/(2*pi),pamp,1e-10)]
print('BUBBLE',bub,flush=True)
# One-sided radical-pair spin benchmark (S initial and mixed nuclear state). Equal S/T reaction rates.
sx=np.array([[0,1],[1,0]],complex)/2;sy=np.array([[0,-1j],[1j,0]],complex)/2;sz=np.diag([.5,-.5]);S=np.array([0,1,-1,0])/np.sqrt(2);Ps=np.outer(S,S); A_T=ch['A_proton_T']
def spin_spectrum(B):
 spec=[]
 for j2 in range(1,10,2):
  j=j2/2; dim=j2+1; m=np.arange(-j,j+1); jp=np.zeros((dim,dim),complex)
  for i,mm in enumerate(m[:-1]):jp[i+1,i]=np.sqrt(j*(j+1)-mm*(mm+1))
  jm=jp.conj().T; J=[(jp+jm)/2,(jp-jm)/(2j),np.diag(m)]
  mult=comb(9,(9-j2)//2)-(comb(9,(9-j2)//2-1) if (9-j2)//2>0 else 0);weight=mult*dim/512
  H=sum(np.kron(np.kron(s,np.eye(2)),jj) for s,jj in zip([sx,sy,sz],J))+(B/A_T)*np.kron(np.kron(sz,np.eye(2))+np.kron(np.eye(2),sz),np.eye(dim)); eig,V=np.linalg.eigh(H); W=abs(V.conj().T@np.kron(Ps,np.eye(dim))@V)**2/dim;gap2=(eig[:,None]-eig[None,:])**2;spec.append((weight,W,gap2))
 return spec

def spin(spec,ratio,fs=1.):
 value=sum(w*np.sum(W*ratio**2/(ratio**2+gap2)) for w,W,gap2 in spec);return float(fs*value+(1-fs)*(1-value)/3)
spin_grid=[]
for I in np.linspace(0,1.5,61):
 spec=spin_spectrum(Bc*I);spin_grid.append([float(I),float(Bc*I),spin(spec,1.),spin(spec,.25),spin(spec,2.)])
# Finite-volume annular surrogate; model coefficients only. Nonnegative source via explicit bounded step and SSPRK2.
# Advected parent and vulnerable product are parent-equivalent amounts. Recovered and loss counters do not advect.
def transport(n,dt_factor=0.8,I=1.,sound=True,ratio=1.,phi=op['photolysis_probability_assumed'],absorb=op['absorption_m2_mol_assumed'],capture=ch['branch_capture_assumed'],recovery=ch['product_recovery_s_inv_assumed'],destruction=ch['product_destruction_s_inv_assumed'],fs=1.,initial_gaussian=False):
 ds=length/n; V=vol/n; adv=vel/ds; x=(np.arange(n)+.5)/n; illum=(x<g['illuminated_fraction']); protected=x>=1-g['protected_fraction']; inc=op['incident_power_W']*illum/illum.sum(); local_h=recovery*protected;local_z=destruction*illum;spec=spin_spectrum(Bc*I); p=np.interp(x,np.arange(2048)/2048,abs(ac2048['p']),period=1) if sound else np.zeros(n)
 local_power=(.5*rho*V*damp*np.interp(x,np.arange(2048)/2048,abs(ac2048['u'])**2,period=1)) if sound else np.zeros(n); # normalize quadrature to actual global phasor dissipation
 if sound:local_power*=acout['fluid_dissipation_W']/local_power.sum()
 # Acoustic pressure averaging of rate only; assumed activation volume. Cycle average exact for sinusoid, constant T0.
 rat=ratio*i0(ch['activation_volume_m3_mol_assumed']*p/(Rgas*T0)); branch=np.array([capture*spin(spec,r,fs) for r in rat]); max_dep=float(np.max(phi*inc/Eph*absorb*op['path_m']/V)); UA=th['jacket_UA_W_K_assumed']/n; C=rho*V*cp; max_step=dt_factor/max(adv+max_dep,adv+max(recovery,destruction),adv+UA/C); steps=math.ceil(duration/max_step); step=duration/steps
 y=np.zeros((3,n)); y[0]=initial/n
 if initial_gaussian:
  shape=1+.5*sum(np.exp(-.5*((x-.3+j)/.06)**2) for j in [-1,0,1]);y[0]=initial*shape/shape.sum()
 # y[2] is sensible energy above T0. All absorbed optical power assigned to heat as explicit thermal-load assumption.
 counts=np.zeros(6); max_mass=0.; min_amount=1.; max_T=T0; trace=[]
 def rhs(y):
  F,P,H=y; absorbW=inc*(-np.expm1(-absorb*op['path_m']*F/V)); q=phi*absorbW/Eph; form=branch*q; rec=local_h*P; loss=(1-branch)*q+local_z*P; T=H/C; heat=absorbW+local_power+pump_mech/n; jacket=UA*T
  f=adv*(np.roll(y,1,axis=1)-y);f[0]-=q;f[1]+=form-rec-local_z*P;f[2]+=heat-jacket
  dc=np.array([rec.sum(),loss.sum(),form.sum(),absorbW.sum(),heat.sum(),jacket.sum()]);return f,dc
 for i in range(steps):
  dy,dc=rhs(y); tmp=y+step*dy; dy2,dc2=rhs(tmp); y=.5*(y+tmp+step*dy2); counts+=.5*step*(dc+dc2)
  max_mass=max(max_mass,abs(y[0].sum()+y[1].sum()+counts[0]+counts[1]-initial)/initial);min_amount=min(min_amount,float(y[:2].min()));max_T=max(max_T,T0+float(y[2].max()/C))
  if i%max(1,steps//120)==0 or i==steps-1:trace.append([(i+1)*step,float(y[0].sum()/initial),float(y[1].sum()/initial),float(counts[0]/initial),float(counts[1]/initial),T0+float(y[2].max()/C)])
 assert min_amount>=-1e-16 and max_mass<1e-10
 cb=coil_batch(I); el=cb['joule_J']+op['incident_power_W']/op['optical_efficiency_assumed']*duration+((acout['fluid_dissipation_W']/ac['driver_efficiency_assumed']) if sound else 0)*duration+pump_mech/th['pump_efficiency_assumed']*duration+th['control_load_W_assumed']*duration
 Y=counts[0]; conv=initial-y[0].sum(); out=dict(n=n,steps=steps,dt_s=step,I_A=I,sound=sound,k_over_A=ratio,phi=phi,absorption=absorb,capture=capture,recovery=recovery,destruction=destruction,initial_singlet=fs,initial_gaussian=initial_gaussian,branch_mean=float(branch.mean()),max_averaged_pressure_rate_change=float(max(rat/ratio-1)),conversion=float(conv/initial),formed_yield=float(counts[2]/initial),isolated_yield=float(Y/initial),isolated_over_converted=float(Y/conv),residual_parent=float(y[0].sum()/initial),vulnerable_product=float(y[1].sum()/initial),loss=float(counts[1]/initial),mass_residual_max=float(max_mass),minimum_amount_mol=min_amount,thermal_residual_J=float(counts[4]-counts[5]-y[2].sum()),max_liquid_T_K=max_T,incident_optical_J=op['incident_power_W']*duration,absorbed_optical_J=float(counts[3]),photon_budget_residual_mol=float(conv-phi*counts[3]/Eph),modeled_electrical_J=float(el),modeled_electrical_J_per_recovered_mol=float(el/Y) if Y>0 else None,excluded_energy='actual bath/containment/separation energy and real driver loss; model precharged coil',coil=cb,trace=trace)
 return out
ref=[]
for n in d['simulation']['grid_cells']:
 q=transport(n); ref.append(q);print('TRANSPORT',n,{k:q[k] for k in ['steps','isolated_yield','mass_residual_max','thermal_residual_J','max_liquid_T_K']},flush=True)
refined_t=transport(128,dt_factor=.4)
scenarios=[]
# Factorial model control comparison + uncertainty corner scenarios, explicitly not physical or global optimality claim.
for name,kw in [('none',dict(I=0,sound=False)),('magnetic_only',dict(I=1,sound=False)),('acoustic_only',dict(I=0,sound=True)),('both',dict(I=1,sound=True)),('slow_spin',dict(ratio=.25)),('fast_spin',dict(ratio=2)),('triplet_initial',dict(fs=0)),('mixed_initial',dict(fs=.5)),('low_optical',dict(phi=.4,absorb=100)),('high_optical',dict(phi=.8,absorb=300)),('lossy_recovery',dict(capture=.5,recovery=.05,destruction=.02)),('protected_recovery',dict(capture=.9,recovery=.5,destruction=.001)),('gaussian_initial',dict(initial_gaussian=True))]:
 q=transport(64,**kw);q['name']=name;scenarios.append(q);print('SCENARIO',name,q['isolated_yield'],flush=True)
res=dict(provenance='Local Python reduced-order model. Synthetic optical and kinetic coefficients; no actual chemical yield or safety rating.',environment=dict(python=sys.version,numpy=np.__version__,scipy=scipy.__version__,platform=platform.platform()),geometry=geo,coil=coil,control=controls,control_refined_stuck_feedback=refined,acoustic=acout,bubble_natural_Hz=w0/(2*pi),bubble=bub,spin_scan=spin_grid,transport_reference=ref,transport_time_refinement=refined_t,scenarios=scenarios)
(ROOT/'results/digital_twin_v13.json').write_text(json.dumps(res,indent=2,allow_nan=False))
np.savez_compressed(ROOT/'results/field_maps_v13.npz',coil_dx=dx,coil_z=zz,coil_Br_T_A=br,coil_Bz_T_A=bz,acoustic_p=ac2048['p'],acoustic_u=ac2048['u'])
# Engineering diagnostics, not artist render.
plt.rcParams.update({'font.size':9,'figure.dpi':140});fig,axs=plt.subplots(2,2,figsize=(7.2,5.7),layout='constrained');ax=axs[0,0];sc=ax.scatter(dx*1e3,zz*1e3,c=mag*1e3,s=3);ax.set(xlabel='Radial offset (mm)',ylabel='Axial offset (mm)',title='Field at 1 A (sampled lumen)');ax.set_aspect('equal');fig.colorbar(sc,ax=ax,label='mT');ax=axs[0,1];ax.plot(np.arange(2048)/2048,abs(ac2048['p'])/np.sqrt(2));ax.set(xlabel='Ring turn',ylabel='RMS pressure (Pa)',title='Linear acoustic phasor');ax=axs[1,0];x=np.array(ref[-1]['trace']);ax.plot(x[:,0],x[:,1:5],label=['Parent','Vulnerable','Recovered','Loss']);ax.set_ylim(-.02,1.02);ax.legend(fontsize=7);ax.set(xlabel='Time (s)',ylabel='Parent-equivalent fraction',title='Synthetic chemistry ledger');ax=axs[1,1];
for q in controls:
 if q['fault'] in ['none','flow_loss','stuck_feedback']:
  x=np.array(q['trace']);ax.plot(x[:,0],x[:,1],label=q['fault'])
ax.set_ylim(-.05,2.1); ax.scatter([2.004],[controls[-1]['peak_current_A']],marker='x',color='black',label='Tracked fault peak');ax.legend(fontsize=7);ax.set(xlabel='Time (s)',ylabel='Current (A)',title='Modeled current & inhibit');fig.savefig(ROOT/'figures/digital_twin_v13.pdf');plt.close(fig)
print('DONE',flush=True)
