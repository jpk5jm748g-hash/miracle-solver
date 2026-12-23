from simulate import *
import scipy, time
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from functools import lru_cache
# Exact signs on N=2 determinants, mode order (site, valley, spin).
basis=[sum(1<<i for i in x) for x in itertools.combinations(range(8),2)]; lookup={s:i for i,s in enumerate(basis)}
def apply(s,ops):
 a=1
 for k,create in ops:
  if bool(s>>k&1)==create:return None,0
  a*=(-1)**((s&((1<<k)-1)).bit_count());s^=1<<k
 return s,a
@lru_cache(None)
def op(ops):
 M=np.zeros((28,28))
 for j,s in enumerate(basis):
  o,a=apply(s,ops)
  if a:M[lookup[o],j]=a
 return M
O=np.array([[sum(op(((4*r+f,False),(4*p+f,True))) for f in range(4)) for r in range(2)] for p in range(2)])
C=np.zeros((2,2,2,2,28,28))
for p,r,q,s in itertools.product(range(2),repeat=4):
 for f,g in itertools.product(range(4),repeat=2): C[p,r,q,s]+=0.5*op(((4*r+f,False),(4*s+g,False),(4*q+g,True),(4*p+f,True)))
N=[op(((i,False),(i,True))) for i in range(8)]; V=sum(N[i] for i in [2,3,6,7])*D['valley_splitting_meV']
P=np.array([lookup[(1<<i)|(1<<(4+j))] for i in range(2) for j in range(2)]); W=np.eye(28)[:,P]; S=(W[:,1]-W[:,2])/np.sqrt(2); Tr=(W[:,1]+W[:,2])/np.sqrt(2); Q=np.eye(28)-W@W.T

def coul(st,w):
 X,Y,F,K,dx,dy=st; nx,ny=X.shape
 xx=np.arange(-nx+1,nx)*dx; yy=np.arange(-ny+1,ny)*dy
 kern=C0/np.sqrt(xx[:,None]**2+yy[None,:]**2+D['coulomb_softening_nm']**2)
 rho=np.array([[(w[:,p]*w[:,r]).reshape(nx,ny) for r in range(2)] for p in range(2)])
 conv=np.array([[fftconvolve(rho[q,s],kern,mode='same') for s in range(2)] for q in range(2)])
 return np.einsum('prxy,qsxy->prqs',rho,conv)

def getrow(st,b):
 e,w,pos,h,res,pot=solveorb(st,b)
 for j in range(2):w[:,j]*=np.sign(w[:,j].sum()) or 1
 h=w.T@((st[3]+sparse.diags(pot))@w); c=coul(st,w)
 H=np.einsum('pr,prij->ij',h,O)+np.einsum('prqs,prqsij->ij',c,C)+V
 H-=np.trace(H)/28*np.eye(28) # Zeeman rotating frame; common scalar removed
 assert np.linalg.norm(H-H.T)<1e-9
 return e,w,pos,h,c,H,res,pot

def row(st,b):
 e,w,pos,h,c,H,res,pot=getrow(st,b)
 return dict(b_V=float(b),t_meV=float(-h[0,1]),U_meV=float(c[0,0,0,0]),V_meV=float(c[0,0,1,1]),K_meV=float(c[0,1,1,0]),gap_meV=float(e[2]-e[1]),separation_nm=float(pos[1]-pos[0]),residual_meV=float(res)),H,w

def report():
 ff=fields(2); bs=np.linspace(-.025,.065,37); conv=[]; Hs=[]; Ws=[]; sweep=[]
 for dx in [4,3,2]:
  st=orbital_setup(dx,ff)
  for b in [0.,.045]:
   r,_,_=row(st,b);conv.append(dict(dx_nm=dx,**r))
 print('grid convergence',conv,flush=True)
 st=orbital_setup(3,ff)
 for b in bs:
  r,H,w=row(st,b);Hs.append(H);Ws.append(w);sweep.append(r)
 Hs=np.array(Hs); interp=CubicSpline(bs,Hs,axis=0);np.savez_compressed('hamiltonians.npz',b_V=bs,H_meV=Hs,basis=np.array(basis),logical_indices=P)
 errs=[np.linalg.norm(getrow(st,b)[5]-interp(b),2) for b in (bs[1:]+bs[:-1])/2]
 e,w,pos,h,c,H,res,pot=getrow(st,.045); J=[]
 for f in st[2]:
  m=-1000*w.T@(f[:,None]*w);J.append([m[0,0]-m[1,1],-m[0,1],(m[0,0]+m[1,1])/2])
 J=np.array(J).T;rates=[]
 for j in range(1,len(bs)-1):
  ww=Ws[j];dw=(Ws[j+1]-Ws[j-1])/(bs[j+1]-bs[j-1]);rates.append(np.linalg.norm(dw-ww@(ww.T@dw),2))
 # pulse: actual electrode sinusoidal ramp, inverse RC command
 idle=-.02; peak=.045; ramp=.4; tau=D['control_R_ohm']*D['control_C_F']*1e9
 def evol(H,dt):
  eig,vec=np.linalg.eigh(H);return (vec*np.exp(-1j*eig*dt/hbar))@vec.T
 def prop_ramp(n):
  A=np.eye(28,dtype=complex)
  for j in range(n):
   b=idle+(peak-idle)*np.sin(np.pi*(j+.5)/(2*n))**2; A=evol(interp(b),ramp/n)@A
  return A
 A=prop_ramp(3200)
 def prop(hold,AA=A):return AA.T@evol(interp(peak),hold)@AA
 def ratio(h):
  M=prop(h);return (S@M@S)/(Tr@M@Tr)
 # infer dominant singlet-triplet energy difference using projected spin eigenstates
 ee,rr=np.linalg.eigh(interp(peak)); ss=ee[np.argmax(abs(rr.T@S)**2)];tt=ee[np.argmax(abs(rr.T@Tr)**2)];Jex=tt-ss
 if abs(Jex)<1e-9:raise RuntimeError('vanishing exchange')
 grid=np.linspace(0,2*2*np.pi*hbar/abs(Jex),1201);ph=np.unwrap(np.angle([ratio(x) for x in grid])); target=np.pi/2+2*np.pi*(math.ceil((ph[0]-np.pi/2)/(2*np.pi)) if ph[-1]>ph[0] else math.floor((ph[0]-np.pi/2)/(2*np.pi)))
 cross=np.where((ph[:-1]-target)*(ph[1:]-target)<=0)[0];j=cross[0];hold=brentq(lambda x: np.imag(ratio(x)*np.exp(-1j*target)),grid[j],grid[j+1],xtol=1e-14)
 ideal=W@(np.eye(4)+(1j-1)*np.outer(W.T@S,W.T@S))
 def metrics(M):
  C=ideal.conj().T@M@W;phase=np.angle(np.trace(C));err=np.linalg.norm(M@W*np.exp(-1j*phase)-ideal,2);leak=np.linalg.norm(Q@M@W,2)**2
  return dict(error_norm=float(err),leak_probability=float(leak),avg_fidelity=float((np.trace(C.conj().T@C).real+abs(np.trace(C))**2)/20),worst_lower=float(max(0,1-err**2)))
 m=metrics(prop(hold));gconv=[]
 for n in [400,800,1600,3200,6400]:
  M=prop(hold,prop_ramp(n));gconv.append(dict(n=n,**metrics(M),delta_from_n3200=float(np.linalg.norm((M-prop(hold))@W,2))))
 print('gate',hold,Jex,gconv,flush=True)
 T=2*ramp+hold; q=D['dac_span_V']/(2**D['dac_bits']-1); B=peak-idle
 def wav(t):
  if t<ramp:return idle+B*np.sin(np.pi*t/(2*ramp))**2,B*np.pi/(2*ramp)*np.sin(np.pi*t/ramp)
  if t<ramp+hold:return peak,0.
  s=(T-t)/ramp;return idle+B*np.sin(np.pi*s/2)**2,-B*np.pi/(2*ramp)*np.sin(np.pi*s)
 mix=D['benchmark_noise']['valley_mixing_rad'];mixop=np.zeros((28,28))
 for sp in [0,1]:
  for f,g,sgn in [(sp,2+sp,1),(2+sp,sp,-1)]:
   a=op(((4+g,False),(f,True)));mixop+=sgn*(a+a.T)
 def noisy_run(off,mx,ns):
  dt=T/ns;M=np.eye(28,dtype=complex);v=idle;ts=[];vs=[];lm=0
  for j in range(ns):
   t=(j+.5)*dt;b,bd=wav(t);cmd=np.round((b+tau*bd+off)/q)*q
   mid=cmd+(v-cmd)*np.exp(-dt/(2*tau));v=cmd+(v-cmd)*np.exp(-dt/tau);b=mid
   hop=float(np.interp(b,bs,[r['t_meV'] for r in sweep]));H=interp(b)+np.sin(mx)*hop*mixop+(1-np.cos(mx))*hop*(O[0,1]+O[1,0]);M=evol(H,dt)@M
   if j%max(1,ns//200)==0:ts.append(t);vs.append([b,cmd]);lm=max(lm,float(np.linalg.norm(Q@M@W,2)**2))
  return dict(offset_V=off,mix_rad=mx,steps=ns,**metrics(M),max_sampled_transient_leak=lm),np.array(ts),np.array(vs)
 noise=[]
 for off in [-1e-5,0,1e-5]:
  for mx in [0,mix]:
   rr,ts,vs=noisy_run(off,mx,4800);noise.append(rr)
 # repeat worst stress case at double time resolution
 worst=min(noise,key=lambda x:x['avg_fidelity']);rr,ts,vs=noisy_run(worst['offset_V'],worst['mix_rad'],9600);noise.append(rr)
 print('noise',noise,flush=True)
 tn=T*1e-9;T1=D['benchmark_noise']['T1_s'];Tp=D['benchmark_noise']['Tphi_s'];p1=1-np.exp(-tn/T1);pz=(1-np.exp(-tn/Tp))/2;pbench=1e-3;p_unc=1-(1-pbench)**5-5*pbench*(1-pbench)**4
 kT=constants.k/constants.e*1000*D['temperature_K'];ev=D['valley_splitting_meV'];ez=D['g_factor']*constants.physical_constants['Bohr magneton in eV/T'][0]*1000*D['magnetic_field_T'];L=D['readout_L_H'];Cr=D['readout_C_F'];f0=1/(2*np.pi*np.sqrt(L*Cr));qr=D['readout_Q'];sig=D['readout_noise_A_per_sqrtHz']/np.sqrt(2*D['readout_integration_s']);perr=.5*erfc(D['readout_current_difference_A']/(2*np.sqrt(2)*sig));read=dict(f0_Hz=f0,ringdown_s=qr/(np.pi*f0),assumed_white_noise_error=float(perr),thermal_valley_excited=1/(1+np.exp(ev/kT)),thermal_spin_excited=1/(1+np.exp(ez/kT)),RC_tau_s=tau*1e-9,DAC_LSB_V=q,RC_3dB_Hz=1/(2*np.pi*tau*1e-9),voltage_command_bound_V=max(abs(idle),abs(peak))+tau*B*np.pi/(2*ramp),T1_decay_probability=float(p1),phase_flip_probability=float(pz),five_code_iid_Pauli_weight_ge2=float(p_unc))
 out=dict(versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),constants=dict(hbar_meV_ns=hbar,kin_meV_nm2=kin,coulomb_meV_nm=C0),convergence=conv,sweep=sweep,interpolation_midpoint_max_meV=max(errs),virtual_gate_J_meV_per_V=J.tolist(),virtual_gate_condition=float(np.linalg.cond(J)),basis_derivative_sample_max_per_V=max(rates),gate=dict(idle_V=idle,peak_V=peak,ramp_ns=ramp,hold_ns=hold,total_ns=T,exchange_meV=float(Jex),convergence=gconv,nominal=m),noise=noise,readout=read)
 Path('results.json').write_text(json.dumps(out,indent=2));
 with open('sweep.csv','w') as f:wr=csv.DictWriter(f,fieldnames=sweep[0]);wr.writeheader();wr.writerows(sweep)
 plt.rcParams.update({'font.size':9,'pdf.fonttype':42});fig,axs=plt.subplots(2,2,figsize=(8,6));x,y,fs=ff;Vmap=D['plunger_V']*(fs[0]+fs[2])+.045*fs[1];im=axs[0,0].pcolormesh(x,y,-1000*Vmap.T,shading='auto');axs[0,0].set(xlim=(-130,130),ylim=(-80,80),xlabel='x (nm)',ylabel='y (nm)',title='Well-plane potential (meV)');fig.colorbar(im,ax=axs[0,0]);X,Y=st[:2];axs[0,1].contourf(X,Y,(w[:,0]**2+w[:,1]**2).reshape(X.shape),levels=20);axs[0,1].set(xlabel='x (nm)',ylabel='y (nm)',title='Two-orbital probability weights');axs[1,0].semilogy(bs*1e3,[abs(r['t_meV']) for r in sweep],label='t');axs[1,0].semilogy(bs*1e3,[r['gap_meV'] for r in sweep],label='orbital gap');axs[1,0].set(xlabel='Barrier voltage (mV)',ylabel='Energy (meV)');axs[1,0].legend();axs[1,1].plot(ts,vs*1e3);axs[1,1].legend(['electrode','DAC command']);axs[1,1].set(xlabel='Time (ns)',ylabel='Voltage (mV)',title='RC-compensated pulse');fig.tight_layout();fig.savefig('SIMULATION.pdf');plt.close(fig)
 print('done',read,flush=True)
if __name__=='__main__':report()
