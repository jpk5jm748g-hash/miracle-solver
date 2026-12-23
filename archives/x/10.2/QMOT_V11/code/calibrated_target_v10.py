"""Inverse design and calibrated-rate target; arithmetic certificates of reduced model.
Not a claim that the geometry reaches these material or thermal targets.
"""
from pathlib import Path
import numpy as np, json, math, itertools
from fractions import Fraction as F
from scipy.constants import h,c,k
from scipy.optimize import differential_evolution, brentq
from scipy.linalg import expm
from device_sim_v10 import band,center,rail,scattering,capupper
ROOT=Path(__file__).resolve().parents[1];D=json.loads((ROOT/'data/design_v10.json').read_text());O=D['operation'];G=json.loads((ROOT/'data/fields_v10.json').read_text());R=json.loads((ROOT/'data/device_results_v10.json').read_text());fm=O['f_m_Hz'];fo=c/O['lambda_o_m'];fp=fo-fm;W=5.;nu=O['noise_cap_input'];g0=12000.;Qm=1e5;Qo=Qp=3e9;R4=900.;T0=.02;Tmax=.1;Pmax=1e-7;DT=Tmax**4-T0**4
# Feedback adjusts pump occupancy based on measured g0 and Qp. Assume bounded calibration error.
# Worst coupling target, worst material and thermal tolerances are all used simultaneously.
im=fm/(2*Qm)/1e6;io=fo/(2*Qo)/1e6
Pcap=min(Pmax,DT/(1.1*R4));Jmax=g0*.9*math.sqrt(Pcap*.9*Qp/(h*fp*2*math.pi*fp))/1e6/1.01*0.999
E=.01;L=.10;delta=.1;Jtol=.01;corn=np.array(list(itertools.product([1-E,1+E],[1-E,1+E],[1-L,1+L],[1-L,1+L],[(1-Jtol)**2,(1+Jtol)**2])))

def bound(em,eo,j,grid=128,exact=False):
  # Inverse-efficiency maximum at rectangular corners; common frequency remains quartic.
  if exact:
    r=F;em,eo,imq,ioq,j=map(lambda x:r(str(x)),[em,eo,im,io,j]);dq=r('.1');wq=r(5);s=wq/grid;M=r(0);S=r(0)
    for emr,eor,imr,ior,y in itertools.product([r('.99')*em,r('1.01')*em],[r('.99')*eo,r('1.01')*eo],[r('.9')*imq,r('1.1')*imq],[r('.9')*ioq,r('1.1')*ioq],[(r('.99')*j)**2,(r('1.01')*j)**2]):
      a=emr+imr;b=eor+ior;den=4*emr*eor*y;ab=a*b+y;x=wq+dq
      equal=max(ab**2,(ab-x*x)**2+x*x*(a+b)**2)/den
      v=ab+dq**2;C=v*v+dq**2*(a-b)**2;B=(a+b)**2-2*v;linear=2*dq*abs((a+b)*(a-b));err=max(abs(2*B),abs(12*wq*wq+2*B))*s*s/8
      M=max(M,equal,(max((n*s)**4+B*(n*s)**2+linear*n*s+C for n in range(grid+1))+err)/den)
      S=max(S,((ab-dq*dq)**2+dq*dq*(a+b)**2)/den,C/den)
    return {'band_eta_lower':float(1/M),'center_eta_lower':float(1/S),'band_fraction':str(1/M),'center_fraction':str(1/S),'noise_upper':float(r('.1')*r('1.1')*imq/(r('.99')*em))}
  ee,ff,ii,oo,yy=(corn*np.array([em,eo,im,io,j*j])).T;a=ee+ii;b=ff+oo;den=4*ee*ff*yy;ab=a*b+yy;v=ab+delta**2;C=v*v+delta**2*(a-b)**2;B=(a+b)**2-2*v;l=2*delta*np.abs((a+b)*(a-b));t=np.linspace(0,W,grid+1);eq=np.maximum(ab**2,(ab-(W+delta)**2)**2+(W+delta)**2*(a+b)**2)/den
  err=np.maximum(abs(2*B),abs(12*W*W+2*B))*(W/grid)**2/(8*den)
  opp=(t[None,:]**4+B[:,None]*t[None,:]**2+l[:,None]*t[None,:]+C[:,None])/den[:,None]
  return 1/max(eq.max(),(opp.max(axis=1)+err).max())
em_min=.1*1.1*im/(.99*nu)
def unpack(z):return em_min+math.exp(z[0]),math.exp(z[1]),Jmax*math.exp(z[2])
s=differential_evolution(lambda z:-bound(*unpack(z)),[(-15,6),(-6,6),(-6,0)],seed=904,popsize=12,maxiter=250,tol=1e-9,polish=True)
em,eo,j=unpack(s.x);em=max(em,em_min*(1+1e-8));cert=bound(em,eo,j,grid=512,exact=True)
P=h*fp*2*math.pi*fp/Qp*(j*1e6/g0)**2;Pworst=h*fp*2*math.pi*fp/(.9*Qp)*(1.01*j*1e6/(.9*g0))**2;T=(T0**4+R4*P)**.25
eta0=center(em,eo,im,io,j);etab=band(em,eo,im,io,j);n=1/math.expm1(h*fm/(k*T));noise=n*im/em
# Use RWA-independent exact linearized doubled model (one optical signal mode, no extra parasitic optical modes).
def bogoliubov(em,eo,im,io,j):
 K=np.array([[math.sqrt(2*em),math.sqrt(2*im),0.,0.],[0.,0.,math.sqrt(2*eo),math.sqrt(2*io)]]);K2=np.block([[K,np.zeros_like(K)],[np.zeros_like(K),K]]);Damp=np.diag([em+im,eo+io]);om=fm/1e6;H=np.array([[om,j],[j,om]]);P=np.array([[0.,j],[j,0.]]);A=np.block([[-Damp-1j*H,-1j*P],[1j*P,-Damp+1j*H]]);Jm=np.diag([1.]*4+[-1.]*4);res=0.;mx=0.;eta=[];vac=[];therm=[]
 for w in np.linspace(-5,5,1001):
  S=np.eye(8)-K2.T@np.linalg.solve(-1j*(om+w)*np.eye(4)-A,K2);res=max(res,float(np.linalg.norm(S@Jm@S.conj().T-Jm,ord=2)));v=float(np.sum(abs(S[2,4:])**2));nn=n*(abs(S[2,1])**2+abs(S[2,5])**2)+v;e=float(abs(S[2,0])**2);eta.append(e);vac.append(v/e);therm.append(nn/e);mx=max(mx,abs(e-abs(scattering(em,eo,im,io,j,w)[2,0])**2))
 return {'stable':bool(max(np.real(np.linalg.eigvals(A)))<0),'max_real_drift_MHz':float(max(np.real(np.linalg.eigvals(A)))),'commutator_max_residual':res,'max_efficiency_difference':mx,'min_signal_coefficient':min(eta),'max_vacuum_input_noise':max(vac),'max_total_input_noise':max(therm),'scope':'linearized two-mode counterrotating benchmark, not a device multi-sideband model'}
# Gaussian pulse propagation in finite time, all four output ports. Normalized Fourier pulse.
def wavepacket(em,eo,im,io,j,sigma=2.5):
 w=np.linspace(-30,30,6001);weight=np.exp(-w*w/(2*sigma*sigma));weight/=np.trapezoid(weight,w);s=np.array([scattering(em,eo,im,io,j,x)[:,0] for x in w]);pop=np.trapezoid(weight[:,None]*abs(s)**2,w,axis=0);delay=np.linspace(-.1,.3,801);over=np.array([abs(np.trapezoid(weight*s[:,2]*np.exp(-1j*2*np.pi*w*t),w))**2 for t in delay]);q=int(over.argmax());return {'gaussian_sigma_MHz':sigma,'optical_transfer':float(pop[2]),'microwave_reflection':float(pop[0]),'microwave_internal_loss':float(pop[1]),'optical_internal_loss':float(pop[3]),'photon_balance_error':abs(float(pop.sum())-1),'optimal_delay_ns':float(delay[q]*1000),'unconditional_overlap_same_gaussian':float(over[q]),'conditional_shape_overlap':float(over[q]/pop[2])}
# Exact RF port retuning using admittance and slope (lumped circuit only).
def rf(em,im,tag):
 C=G['electrostatic'][-1]['C_total_F'];om=2*np.pi*fm;Z=50.
 def Y(Cc,w):return 1/(Z+1/(1j*w*Cc))
 def vals(Cc):
  ext=Y(Cc,om);L=1/(om*(om*C+ext.imag));x=om*Z*Cc;Bp=Cc*(1-x*x)/(1+x*x)**2;Ce=.5*(C+1/(om*om*L)+Bp);return L,Ce,ext.real
 def fun(Cc):
  _,Ce,Gx=vals(Cc);return Gx/Ce-4*np.pi*em*1e6
 Cc=brentq(fun,1e-21,1e-12,xtol=1e-25);L,Ce,Gx=vals(Cc);Ri=1/(4*np.pi*im*1e6*Ce);f=np.linspace(fm-200e6,fm+200e6,20001);w=2*np.pi*f;zin=1/(1j*w*Cc)+1/(1/Ri+1j*(w*C-1/(w*L)));S=(zin-Z)/(zin+Z);k=np.argmin(abs(S));coef=[Cc*Z*C,C+Cc+Cc*Z/Ri,1/Ri+Cc*Z/L,1/L] # multiply nodal Y by s(1+sRc)
 poles=np.roots(coef);pair=poles[np.argmax(poles.imag)];net=f'''{tag} V10 RF lumped circuit (preliminary; no optical loading)
V1 in 0 AC 1
Rport in port 50
Cc port tank {Cc:.17g}
Ct tank 0 {C:.17g}
Lt tank 0 {L:.17g}
Ri tank 0 {Ri:.17g}
.control
ac lin 10001 4.8G 5.2G
wrdata rf_{tag}.txt frequency v(tank)
quit
.endc
.end
''';(ROOT/'code'/f'rf_{tag}_v10.cir').write_text(net)
 return {'C_total_F':C,'coupling_C_F':Cc,'retuned_L_H':L,'effective_C_F':Ce,'parallel_R_ohm':Ri,'admittance_resonance_Hz':fm,'pole_frequency_Hz':float(pair.imag/(2*np.pi)),'pole_loaded_halfwidth_Hz':float(-pair.real/(2*np.pi)),'pole_target_halfwidth_Hz':(em+im)*1e6,'reflection_min_Hz':float(f[k]),'min_reflection_power':float(abs(S[k])**2),'resonance_susceptance_residual_S':abs(float(om*C-1/(om*L)+Y(Cc,om).imag)),'scope':'exact lumped network frequency response and slope matching; not layout-extracted S parameters'}
base=R['rows'][2];up=R['rows'][4]
result={'scope':'calibrated target assumes closed-loop +/-1% on J and port couplings, +/-10% internal losses, +/-0.1 MHz detuning; not extracted physical targets','Q_o_Q_p':Qo,'Q_m':Qm,'R4':R4,'g0_Hz':g0,'J_MHz':j,'im_MHz':im,'io_MHz':io,'em_MHz':em,'eo_MHz':eo,'P_W':P,'P_worst_W':Pworst,'T_nom_K':T,'T_worst_K':(T0**4+1.1*R4*Pworst)**.25,'noise_nominal':noise,'eta_center':eta0,'eta_band':etab,'certificate':cert,'optimization_success':bool(s.success),'nominal_rail':rail(etab,etab*noise),'common_degraded_rail_certificate':rail(cert['band_eta_lower'],cert['band_eta_lower']*cert['noise_upper']),'system_eta':etab*.9*.7,'system_rail':rail(etab*.9*.7,etab*noise*.7),'base_rf':rf(base['em_MHz'],base['im_MHz'],'base'),'target_rf':rf(em,im,'target'),'wavepacket_base':wavepacket(base['em_MHz'],base['eo_MHz'],base['im_MHz'],base['io_MHz'],base['J_MHz']),'wavepacket_target':wavepacket(em,eo,im,io,j),'bogoliubov_target':bogoliubov(em,eo,im,io,j)}
# Single-band Gaussian RWA channel is separately scoped from non-RWA channel.
assert Pworst<=Pmax*(1+1e-9) and result['T_worst_K']<=.1+1e-10 and cert['noise_upper']<=nu+1e-12
assert result['bogoliubov_target']['stable'] and result['bogoliubov_target']['commutator_max_residual']<1e-9
result['system_power']={'source_pump_W':P/O['pump_line_transmission'],'laser_wall_W':P/O['pump_line_transmission']/O['laser_wall_efficiency'],'cryo_incremental_W':P*(300/T0-1)/O['cryo_fraction_Carnot'],'signal_input_W':h*fm*O['band_Hz'],'signal_output_W':h*fo*O['band_Hz']*result['system_eta']}
result['system_power']['incremental_energy_efficiency']=result['system_power']['signal_output_W']/sum(result['system_power'][k] for k in ('laser_wall_W','cryo_incremental_W','signal_input_W'))
(ROOT/'data/calibrated_target_v10.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
