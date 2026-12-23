"""V11 model-level resource converses, direct-band construction and pulse simulation.
Frequency symbols in MHz are angular rates divided by 2*pi.
No specialized external solver is invoked here; this is local Python arithmetic/ODE.
"""
from pathlib import Path
import json, math, platform
import numpy as np
from scipy.constants import h,k,c
from scipy.optimize import minimize_scalar,brentq
from scipy.integrate import solve_ivp, simpson
from scipy.interpolate import CubicSpline
P=Path(__file__).resolve().parents[1]; D=json.loads((P/'data/design_v11.json').read_text()); o=D['operation']; F=json.loads((P/'data/fields_v11.json').read_text()); old=json.loads((P/'data/fields_v10.json').read_text()); fm=o['f_m_Hz'];fo=c/o['lambda_o_m'];fp=fo-fm;W=o['band_Hz']/2e6;nu=o['noise_cap_input'];im=fm/(2*o['Q_m'])/1e6;Qo=o['Q_o_proxy'];Qp=o['Q_p_proxy'];io=fo/(2*Qo)/1e6;T0=o['bath_K'];Tl=o['T_limit_K'];du=Tl**4-T0**4;nlim=1/math.expm1(h*fm/(k*Tl));R4=F['thermal'][-1]['R4_K4_W'];Pcw=min(o['cold_budget_W'],du/R4);g0=F['electrostatic'][-1]['scalar_g0_Hz'];kp=2*np.pi*fp/Qp;pp=h*fp*kp

def eff(em,eo,j,w):
 a=em+im;b=eo+io;return 4*em*eo*j*j/((a*b+j*j-w*w)**2+w*w*(a+b)**2)
def best_eo(em,j):
 a=em+im;y=j*j;A=a*a+W*W;C=(a*io+y-W*W)**2+W*W*(a+io)**2
 cand=[io+y/a,math.sqrt(C/A)]
 if 2*y-W*W-a*a>io*io:cand.append(math.sqrt(2*y-W*W-a*a)-io)
 return max(((min(eff(em,eo,j,0),eff(em,eo,j,W)),eo) for eo in cand if eo>0),key=lambda q:q[0])
def optimize(j,T):
 n=1/math.expm1(h*fm/(k*T));emin=max(n*im/nu,1e-9);logs=np.linspace(math.log(emin),math.log(max(emin*10,1000*(W+j+io))),241)
 values=[best_eo(math.exp(x),j)[0] for x in logs];ix=int(np.argmax(values)); cand=[(values[ix],math.exp(logs[ix]))]
 if 0<ix<len(logs)-1:
  z=minimize_scalar(lambda x:-best_eo(math.exp(x),j)[0],bounds=(logs[ix-1],logs[ix+1]),method='bounded',options={'xatol':1e-12});cand.append((-z.fun,math.exp(z.x)))
 v,em=max(cand);v,eo=best_eo(em,j);return {'eta_band':v,'eta_center':eff(em,eo,j,0),'em_MHz':em,'eo_MHz':eo,'J_MHz':j,'T_K':T,'noise':n*im/em}
def jcut(eta,T,noise=nu,im=im,io=io):
 n=1/math.expm1(h*fm/(k*T));y=max(2/(1-eta),1+n/noise);return math.sqrt(eta*im*io*y*y/((1-eta)*y-1))
def jband(eta):
 # Sharp lossless two-mode minimax; eta>=3/4 branch.
 s=math.sqrt(1-eta);return W*math.sqrt((1+s)/(4*s)) if eta>=.75 else W*math.sqrt(eta)
def centerupper(j,im=im,io=io):
 return j*j/(im*io)/(1+math.sqrt(1+j*j/(im*io)))**2

def cw(g,Qo=Qo,Qp=Qp,R=R4):
 global io
 save=io;io=fo/(2*Qo)/1e6;pc=min(o['cold_budget_W'],du/R);p_ph=h*fp*2*np.pi*fp/Qp
 rows=[]
 for f in np.geomspace(.001,1,121):
  p=pc*f;T=(T0**4+R*p)**.25;j=g*math.sqrt(p/p_ph)/1e6;rows.append(dict(P_W=p,**optimize(j,T)))
 r=max(rows,key=lambda q:q['eta_band']);maxj=g*math.sqrt(pc/p_ph)/1e6
 out=dict(g0_Hz=g,Qo=Qo,Qp=Qp,R4=R,Pcap_W=pc,center_upper=centerupper(maxj,io=io),**r);io=save;return out
rows=[cw(g0),cw(o['g0_conservative_Hz']),cw(old['electrostatic'][-1]['scalar_g0_Hz'],3.9562477775e6,3.9562477775e6,old['thermal'][-1]['R4_K4_W']),cw(g0,1e8,1e8),cw(g0,3e9,3e9)]

# Inverse target: rigorous analytic lower bound and numerical feasible construction.
tr=o['pulse_ramp_s'];tp=o['pulse_plateau_s'];L=2*tr+tp;targets=[]
for eta in [.5,.95,.99]:
 jl=max(jcut(eta,Tl),jband(eta));ju=brentq(lambda j:optimize(j,Tl)['eta_band']-eta,jl*.8,max(1e3,jl*3),xtol=1e-10);v=optimize(ju*(1+1e-8),Tl);assert v['eta_band']>=eta-1e-10
 n=(v['J_MHz']*1e6/g0)**2;heat=n*pp;heatlo=pp*(jl*1e6/g0)**2;source_peak=h*fp*n/kp*((np.pi/(2*tr))**2+kp*kp)/o['pump_line_transmission'];thermal=[]
 for C4 in o['C4_sweep_J_per_K4']:
  tau=R4*C4;S=R4*heat*(-math.expm1(-L/tau));period=max(L,-tau*math.log1p(-S/du)) if S<du else None
  thermal.append(dict(C4_J_K4=C4,tau_s=tau,rectangular_single_pulse_K4=S,period_s=period,plateau_duty=tp/period if period else None,temperature_upper_K=(T0**4+S/(-math.expm1(-period/tau)))**.25 if period else None))
 targets.append(dict(target=eta,J_necessary_MHz=jl,J_center_noise_necessary_MHz=jcut(eta,Tl),J_lossless_band_necessary_MHz=jband(eta),P_necessary_W=heatlo,**v,pump_photons=n,P_heat_peak_W=heat,source_peak_W=source_peak,source_limit_pass=source_peak<=o['source_pump_limit_W'],cold_average_duty_upper=min(1,Pcw/heat),thermal=thermal))
# Finite pulse time dynamics: 95% target. Time in microseconds and rates 2pi MHz.
# Vacuum signal equations plus matched outgoing mode thermal noise via adjoint.
v=targets[1]; em,eo,j=v['em_MHz'],v['eo_MHz'],v['J_MHz'];a=em+im;b=eo+io; t1=tr*1e6;t2=tp*1e6;end=2*t1+t2+.6;mid=t1+t2/2;sig=.08

def envelope(t):
 if t<t1:return math.sin(math.pi*t/(2*t1)) if t>=0 else 0.
 if t<t1+t2:return 1.
 if t<2*t1+t2:return math.cos(math.pi*(t-t1-t2)/(2*t1))
 return 0.
def A(t):return -2*np.pi*np.array([[a,1j*j*envelope(t)],[1j*j*envelope(t),b]],complex)
K=np.sqrt(4*np.pi*np.array([em,im,eo,io]));cm=K[0];co=K[2];ki=K[1]
def run_pulse(N,rtol):
 t=np.linspace(0,end,N);raw=np.exp(-(t-mid)**2/(4*sig*sig));norm=np.sqrt(simpson(raw**2,x=t));u=lambda z:np.exp(-(z-mid)**2/(4*sig*sig))/norm
 s=solve_ivp(lambda t,x:A(t)@x+np.array([cm*u(t),0]),[0,end],np.zeros(2,complex),rtol=rtol,atol=rtol/100,t_eval=t,max_step=.003)
 assert s.success
 m,bv=s.y;out=-co*bv;eta=float(simpson(abs(out)**2,x=t));refl=float(simpson(abs(np.array([u(z) for z in t])-cm*m)**2,x=t));lm=float(simpson(ki**2*abs(m)**2,x=t));lo=float(simpson(K[3]**2*abs(bv)**2,x=t));rem=float(np.sum(abs(s.y[:,-1])**2));f=CubicSpline(t,out/np.sqrt(eta));adj=solve_ivp(lambda z,q:-A(z).conj().T@q+np.array([0,co*f(z)]),[end,0],np.zeros(2,complex),rtol=rtol,atol=rtol/100,t_eval=t[::-1],max_step=.003);q=adj.y[:,::-1];Nout=nlim*(ki**2*simpson(abs(q[0])**2,x=t)+(im/a)*abs(q[0,0])**2);return dict(N=N,rtol=rtol,eta=eta,N_out=float(Nout),N_input=float(Nout/eta),reflection=refl,mw_loss=lm,optical_loss=lo,remaining=rem,balance_residual=abs(eta+refl+lm+lo+rem-1),pump_T_bound_K=Tl),t,out
p1,*_=run_pulse(5001,1e-8);p2,t,out=run_pulse(10001,1e-10);np.savetxt(P/'data/pulse_waveform_v11.csv',np.column_stack([t,out.real,out.imag,[envelope(z)**2 for z in t]]),delimiter=',',header='time_us,optical_output_real,optical_output_imag,normalized_pump_population',comments='');assert p2['balance_residual']<1e-7;assert abs(p1['eta']-p2['eta'])<1e-6
# Exact antidegradable region: passive thermal attenuator with eta<=1/2.
# Pointwise no capacity for CW when center upper<1/2, independent of bath occupancy.
for row in rows:row['zero_unassisted_capacity_for_all_frequencies']=row['center_upper']<=.5
outdata=dict(scope='nominal fixed-rate scalar screening, no actual optical Q, thermal C4 or physical pump calibration',python=platform.python_version(),numpy=np.__version__,R4=R4,Pcw_W=Pcw,g0_Hz=g0,im_MHz=im,io_MHz=io,nlim=nlim,cw=rows,targets=targets,pulse_coarse=p1,pulse_fine=p2,via_improvement_percent=100*(F['thermal'][-2]['R4_K4_W']/R4-1),old_zip_sha256='e813fdb1b67bd190e6078da6f725da4a632319c5d8822c29733303fea72ff890')
(P/'data/results_v11.json').write_text(json.dumps(outdata,indent=2));print(json.dumps(outdata,indent=2))
import matplotlib.pyplot as plt
fig,axs=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
for r in rows:
 label=f"Q={r['Qo']:.2g}, g={r['g0_Hz']/1000:.2f} kHz"; # plot actual optimized point rates with proper loss for scenario
 ww=np.linspace(-10,10,401);aa=r['em_MHz']+im;bb=r['eo_MHz']+fo/(2*r['Qo'])/1e6;jr=r['J_MHz'];eta=4*r['em_MHz']*r['eo_MHz']*jr**2/((aa*bb+jr**2-ww**2)**2+ww**2*(aa+bb)**2);axs[0].plot(ww,eta*100,label=label)
axs[0].set_yscale('log');axs[0].set_xlabel('Detuning (MHz)');axs[0].set_ylabel('Photon efficiency (%)');axs[0].legend(fontsize=6);axs[0].axvspan(-5,5,alpha=.08);axs[0].grid(alpha=.2)
axs[1].plot(t,abs(out)**2,label='Output optical flux');axs[1].plot(t,[envelope(x)**2 for x in t],label='Normalized pump photons');axs[1].set_xlabel('Time (us)');axs[1].set_ylabel('Flux (per us) / normalized pump');axs[1].legend(fontsize=8);axs[1].grid(alpha=.2)
fig.savefig(P/'figures/performance_v11.pdf');plt.close(fig)
