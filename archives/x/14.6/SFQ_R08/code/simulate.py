"""Reproducible reference calculations, figures, and finite design-space audit.
All device parameters are illustrative; not extracted from a fabrication PDK.
"""
from pathlib import Path
import csv,json,math
from fractions import Fraction as F
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.constants import h,e,k as kB
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'; FIG=ROOT/'figures'
Phi=h/(2*e); alpha=Phi/(2*np.pi); Ic=100e-6; R=5.; T=4.2; Th=300.
b=.55; beta=.5; kap=.4; pulse=1.2; width=5.; tc=alpha/(Ic*R); EJ=alpha*Ic
C=beta*alpha/(Ic*R**2); L=alpha/(kap*Ic); theta=kB*T/EJ
D=np.array([[1,-1,0],[-1,2,-1],[0,-1,1]],dtype=float); p0=np.arcsin(b); q=p0+2*np.pi
bar=2*(np.sqrt(1-b*b)-b*np.arccos(b))

def save(name,header,rows):
 with (DATA/name).open('w',newline='') as f:
  wr=csv.writer(f);wr.writerow(header);wr.writerows(rows)

def field(u):
 def f(t,y):
  p=y[:3];v=y[3:6];i=np.array([b+u,b,b]);acc=(i-np.sin(p)-kap*D@p-v)/beta
  return np.r_[v,acc,i@v,v@v, v.sum()*b, u*v[0]]
 return f

def solve(tol):
 y0=np.r_[np.full(3,p0),np.zeros(7)]
 s1=solve_ivp(field(pulse),(0,width),y0,rtol=tol,atol=tol*.01,method='DOP853',dense_output=True,max_step=.1)
 s2=solve_ivp(field(0),(width,60),s1.y[:,-1],rtol=tol,atol=tol*.01,method='DOP853',dense_output=True,max_step=.1)
 assert s1.success and s2.success
 t=np.linspace(0,60,3001);y=np.hstack([s1.sol(t[t<=width]),s2.sol(t[t>width])]);return t,y

def U(p,v): return .5*beta*np.sum(v*v,axis=0)+np.sum(1-np.cos(p),axis=0)+.5*kap*np.sum(np.diff(p,axis=0)**2,axis=0)

t,y=solve(1e-11);_,y2=solve(1e-9);p=y[:3];v=y[3:6];w=y[6];heat=y[7];eb=y[8];tr=y[9];stored=U(p,v)-U(p[:,0],v[:,0]); residual=w-heat-stored
slips=(p-p0)/(2*np.pi); j=850; Ecap=U(p[:,j],v[:,j])-3*(1-np.cos(q))-b*np.sum(p[:,j]-q)
assert np.max(abs(residual))<1e-8 and np.max(abs(slips[:,-1]-1))<1e-10
assert Ecap<bar
save('jtl_trace.csv',['time_tc','time_ps','phi1','phi2','phi3','V1_V','V2_V','V3_V','work_J','heat_J','bias_work_J','trigger_work_J','stored_change_J','residual_J'],zip(t,t*tc*1e12,*p,*(v*Ic*R),w*EJ,heat*EJ,eb*EJ,tr*EJ,stored*EJ,residual*EJ))
# rf SQUID at half flux: one Josephson junction and loop inductance.
bl=2.; x=brentq(lambda x:x-bl*np.sin(x),.01,np.pi); barrier=(1-np.cos(x)-x*x/(2*bl))*EJ
Lmem=bl*alpha/Ic
# Example idle bound with exactly zero additional drive and deterministic initial state at capture upper energy.
idle_log_bound=min(0.,(.213967636-bar)/theta+3*17/beta)
# Classical overdamped rectangular pulse at i=2: one-slip window
from scipy.integrate import quad
Tlo=quad(lambda p:1/(2-np.sin(p)),0,np.pi)[0];Thi=Tlo+2*np.pi/np.sqrt(3)
summary={'scope':'illustrative model, no measured PDK, no hardware benchmark','Phi0_Wb':Phi,'Ic_A':Ic,'R_ohm':R,'C_F':C,'L_H':L,'T_K':T,'tau_c_s':tc,'EJ_J':EJ,'beta_c':beta,'theta':theta,'characteristic_frequency_Hz':1/(2*np.pi*tc),'zero_bias_plasma_frequency_Hz':1/(2*np.pi*tc*np.sqrt(beta)),'gap_frequency_note':'requires material gap measurement','I_b_Phi0_J':b*Ic*Phi,'pulse_area_Wb':((p[:,-1]-p[:,0])*alpha).tolist(),'capture_time_s':17*tc,'capture_E_over_EJ':Ecap,'barrier_over_EJ':bar,'jtl_bias_J':eb[-1]*EJ,'jtl_trigger_J':tr[-1]*EJ,'jtl_heat_J':heat[-1]*EJ,'jtl_stored_delta_J':stored[-1]*EJ,'jtl_max_ledger_residual_J':max(abs(residual))*EJ,'solver_comparison_max_phase_error_rad':float(np.max(abs(y[:3]-y2[:3]))),'memory_beta_L':bl,'memory_L_H':Lmem,'memory_minima_offset_rad':x,'memory_barrier_J':barrier,'memory_barrier_over_kBT':barrier/(kB*T),'classical_idle_example_duration_s':17*tc,'classical_idle_upper_bound_log10':idle_log_bound/np.log(10),'RSJ_one_slip_min_duration_tc':Tlo,'RSJ_one_slip_max_duration_tc':Thi,'carnot_COP':T/(Th-T),'carnot_ref_work_per_cold_J':(Th-T)/T,'landauer_cold_J':kB*T*np.log(2),'landauer_300K_J':kB*Th*np.log(2)}
# Exact rational Pareto front for a declared hypothetical 32-bit-add workload.
# One operation = one useful modulo-2^32 sum with input/output traffic accounted in a fixed example ledger.
# Ewall (fJ)= (1+chi)*cold_aJ/1000 + 1e15/(ops/s) + per-op I/O_fJ.
# Clock settings, events, error envelopes and area are scenario inputs, not measurement.
configs=[]; chi=1000; P0=F(1); io=F(10); density=40000
for mode,events,base_aJ,js,frequencies in [('SFQ',256,F('0.114'),4096,[5,10,20,40]),('AQFP',1024,F('0.0014'),8192,[F(1,2),1,2,5])]:
 for n in [1,4,16,64,256]:
  for f in frequencies:
   f=F(f); rate=n*f*10**9; cold=F(11,10)*events*base_aJ; energy=(1+chi)*cold/1000+P0*10**15/rate+io
   area=F(n*js,density)
   # Illustrative externally supplied per-event upper envelope: lower frequency bin -> smaller bound.
   ep=F(1,10**19) if f<=5 else (F(1,10**18) if f<=20 else F(1,10**17))
   err=events*ep
   configs.append((mode,n,f,rate,energy,area,err,cold))
def dom(a,b):
 aa=(-a[3],a[4],a[5],a[6]); bb=(-b[3],b[4],b[5],b[6]);return all(x<=y for x,y in zip(aa,bb)) and any(x<y for x,y in zip(aa,bb))
front=[a for a in configs if not any(dom(b,a) for b in configs)]
assert all(any(a==b for b in front) or any(dom(b,a) for b in front) for a in configs)
head=['mode','lanes','frequency_GHz','rate_ops_s','wall_fJ_per_add','area_mm2','assumed_union_error_upper_per_add','cold_aJ_per_add','pareto']
save('design_space.csv',head,[[a[0],a[1],*map(float,a[2:]),int(a in front)] for a in configs]);save('pareto_exact.csv',head,[[a[0],a[1],*map(str,a[2:]),1] for a in front])
summary['scenario_grid_count']=len(configs);summary['pareto_count']=len(front)
for mode in ['SFQ','AQFP']:
 a=min([a for a in configs if a[0]==mode],key=lambda a:a[4]);summary[mode+'_lowest_scenario_wall']={'lanes':a[1],'GHz':float(a[2]),'ops_s':float(a[3]),'fJ_per_add':float(a[4]),'mm2':float(a[5]),'assumed_error_upper':float(a[6]),'cold_aJ':float(a[7]),'fJ_fixed':float(P0*10**15/a[3])}
(DATA/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
# figures
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':140})
fig,ax=plt.subplots(figsize=(6.6,3.2));
for i in range(3): ax.plot(t*tc*1e12,slips[i],label=f'J{i+1}')
ax.axvline(17*tc*1e12,color='0.4',ls='--',label='certified capture');ax.axhline(1,color='0.6',ls=':');ax.set(xlabel='Time (ps)',ylabel=r'$(\varphi-\varphi_0)/(2\pi)$',xlim=(0,25));ax.legend(ncol=2);fig.tight_layout();fig.savefig(FIG/'jtl_phase.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.6,3.1));
for z,label in [(w,'Source work'),(heat,'Shunt heat'),(stored,'Stored-energy change')]:ax.plot(t*tc*1e12,z*EJ*1e18,label=label)
ax.set(xlabel='Time (ps)',ylabel='Energy (aJ)',xlim=(0,25));ax.legend();fig.tight_layout();fig.savefig(FIG/'jtl_energy.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.6,3.1)); xx=np.linspace(-np.pi,np.pi,500);uu=xx**2/(2*bl)+np.cos(xx);ax.plot(xx,uu);ax.scatter([-x,0,x],[x*x/(2*bl)+np.cos(x),1,x*x/(2*bl)+np.cos(x)]);ax.set(xlabel=r'Phase offset $x=\varphi-\pi$',ylabel=r'$U/E_J$');fig.tight_layout();fig.savefig(FIG/'memory.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.6,3.3));
for mode in ['SFQ','AQFP']:
 a=[a for a in configs if a[0]==mode];ax.scatter([float(z[3])/1e9 for z in a],[float(z[4]) for z in a],label=mode,alpha=.75)
ax.set(xscale='log',yscale='log',xlabel='Useful rate (Gadd/s)',ylabel='Wall energy (fJ/add)');ax.legend();fig.tight_layout();fig.savefig(FIG/'scenario.pdf');plt.close(fig)
print(json.dumps(summary,indent=2))
