from simulate import *
from scipy.linalg import eigh
from scipy.optimize import brentq
# Fixed orbital basis at 45 mV. All retained Coulomb integrals included.
# Spatial symmetric and antisymmetric sectors for lower-valley spin singlet/triplet.
# Fixed basis avoids a missing moving-basis connection. No higher-orbital error certificate.
def setup(n,dx=2):
 st=orbital_setup(dx,fields(2));X,Y,F,K,dx,dy=st;nx,ny=X.shape;b0=.045;pot=-1000*(D['plunger_V']*(F[0]+F[2])+b0*F[1]);H=K+sparse.diags(pot);ev,w=eigsh(H,k=n,sigma=pot.min()-1,which='LM',tol=1e-10,v0=np.cos(np.arange(len(pot))*.7));order=np.argsort(ev);ev=ev[order];w=w[:,order]
 pairs=[(a,c) for a in range(n) for c in range(a,n)];ids={p:i for i,p in enumerate(pairs)};rho=np.array([w[:,a]*w[:,c] for a,c in pairs]);xx=np.arange(-nx+1,nx)*dx;yy=np.arange(-ny+1,ny)*dy;kern=C0/np.sqrt(xx[:,None]**2+yy[None,:]**2+D['coulomb_softening_nm']**2);cv=np.array([fftconvolve(r.reshape(nx,ny),kern,mode='same').ravel() for r in rho]);cc=rho@cv.T;ip=np.array([[ids[tuple(sorted((a,c)))] for c in range(n)] for a in range(n)]);HH=cc[ip[:,None,:,None],ip[None,:,None,:]].reshape(n*n,n*n)+np.diag((ev[:,None]+ev[None,:]).ravel());B=-1000*w.T@(F[1,:,None]*w);BB=np.kron(B,np.eye(n))+np.kron(np.eye(n),B)
 ps=[];pt=[]
 for a in range(n):
  for b in range(a,n):
   u=np.zeros(n*n);u[a*n+b]=1
   if a==b:ps.append(u)
   else:
    u[b*n+a]=1;ps.append(u/np.sqrt(2));v=u.copy();v[b*n+a]=-1;pt.append(v/np.sqrt(2))
 out=[];shift=np.min(ev)*2
 for p in [np.array(ps),np.array(pt)]:out.append((p@HH@p.T-shift*np.eye(len(p)),p@BB@p.T))
 return out
idle=.025;peak=.06;ramp=.6;tau=.1;sample=.1;bits=12;q=.2/(2**bits-1)
def prepare(blocks):
 out=[]
 for H,B in blocks:
  e,u=eigh(H+(idle-.045)*B,subset_by_index=[0,1]);out.append((H,B,u[:,0],e))
 return out

def step(H,B,b,dt,v):
 e,w=eigh(H+(b-.045)*B,check_finite=False,driver='evd');return w@(np.exp(-1j*e*dt/hbar)*(w.T@v))

def rampdata(blocks,peak,ns):
 out=[]
 for H,B,v,eidle in blocks:
  a=v.astype(complex)
  for j in range(ns):a=step(H,B,idle+(peak-idle)*np.sin(np.pi*(j+.5)/(2*ns))**2,ramp/ns,a)
  e,w=eigh(H+(peak-.045)*B,check_finite=False);out.append((a,e,w,v,eidle,H,B))
 return out

def amp(item,hold):
 a,e,w,*_=item;z=w.T@a;return np.sum(z*z*np.exp(-1j*e*hold/hbar))
def findhold(data):
 J=data[1][1][0]-data[0][1][0];rr=lambda t:amp(data[0],t)/amp(data[1],t);grid=np.linspace(0,2*2*np.pi*hbar/abs(J),1501);phase=np.unwrap(np.angle([rr(x) for x in grid]));target=np.pi/2+2*np.pi*math.ceil((phase[0]-np.pi/2)/(2*np.pi));ids=np.where((phase[:-1]-target)*(phase[1:]-target)<=0)[0];j=ids[0];return brentq(lambda x:np.imag(rr(x)*np.exp(-1j*target)),grid[j],grid[j+1]),J

def metric(a,b):
 # singlet has multiplicity 1, triplet 3. Logical input is the lowest dressed orbital in each spin sector.
 c=a/1j;d=b;phase=np.angle(c+3*d);c*=np.exp(-1j*phase);d*=np.exp(-1j*phase)
 leak=max(0,1-min(abs(a)**2,abs(b)**2));err=max(0,2-2*min(c.real,d.real));avg=(abs(c)**2+3*abs(d)**2+abs(c+3*d)**2)/20
 return dict(max_leak_probability=float(leak),avg_fidelity=float(avg),worst_lower=float(max(0,1-err)),phase_error_rad=float(np.angle(a/b/1j)))

def digital(blocks,peak,hold_steps,sub=6,offset=0):
 # 10 GS/s zero order hold, 12-bit AWG, plus analytic first-order RC response per sample.
 T=2*ramp+hold_steps*sample;ns=round(T/sample);a=[v.astype(complex) for H,B,v,ev in blocks];v=idle;max_cmd=0
 for j in range(ns):
  t=(j+.5)*sample
  if t<ramp:s=t/ramp;dv=(peak-idle)*np.pi/(2*ramp)*np.sin(np.pi*s);b=idle+(peak-idle)*np.sin(np.pi*s/2)**2
  elif t<T-ramp:b=peak;dv=0
  else:s=(T-t)/ramp;dv=-(peak-idle)*np.pi/(2*ramp)*np.sin(np.pi*s);b=idle+(peak-idle)*np.sin(np.pi*s/2)**2
  cmd=np.round((b+tau*dv+offset)/q)*q;max_cmd=max(max_cmd,abs(cmd))
  for k in range(sub):
   bv=cmd+(v-cmd)*np.exp(-(k+.5)*sample/sub/tau)
   for i,(H,B,_,__) in enumerate(blocks):a[i]=step(H,B,bv,sample/sub,a[i])
  v=cmd+(v-cmd)*np.exp(-sample/tau)
 # settle under idle command 0.8 ns; includes idle exchange phase
 settle=.8
 for k in range(round(settle/sample)*sub):
  cmd=np.round((idle+offset)/q)*q;bv=cmd+(v-cmd)*np.exp(-sample/sub/(2*tau));v=cmd+(v-cmd)*np.exp(-sample/sub/tau)
  for i,(H,B,_,__) in enumerate(blocks):a[i]=step(H,B,bv,sample/sub,a[i])
 vals=[v0@a0 for (_,__,v0,___),a0 in zip(blocks,a)];return dict(peak_V=peak,hold_steps=hold_steps,substeps=sub,offset_V=offset,total_ns=T+settle,final_voltage_V=v,max_command_V=max_cmd,**metric(*vals))
if __name__=='__main__':
 conv=[];common=None
 for n in [12,16,20,24]:
  blocks=prepare(setup(n));data=rampdata(blocks,peak,120);hold,J=findhold(data);r=dict(n_orbitals=n,hold_ns=hold,peak_exchange_meV=float(J),total_ns=2*ramp+hold,**metric(amp(data[0],hold),amp(data[1],hold)));conv.append(r);print('analog',r,flush=True)
  if n==24:common=(blocks,data,hold)
 blocks,data,hold=common; r2=rampdata(blocks,peak,240);print('analog refine',metric(amp(r2[0],hold),amp(r2[1],hold)),flush=True)
 nh=round(hold/sample);res=[]
 # Calibrate AWG peak by monotone phase bisection with coarse substeps; then test fine time resolution.
 # Fixed discrete samples, no exact analog interpolation claimed.
 for p in np.linspace(.058,.062,9):
  r=digital(blocks,float(p),nh,3);res.append(r);print('digital scan',r,flush=True)
 best=min(res,key=lambda x:abs(x['phase_error_rad']));lo=max(.055,best['peak_V']-.0006);hi=min(.064,best['peak_V']+.0006)
 # Only discrete calibration candidates; maintain same hold sample count.
 for p in np.linspace(lo,hi,9):res.append(digital(blocks,float(p),nh,3))
 best=min(res,key=lambda x:x['avg_fidelity']*-1);print('best coarse',best,flush=True)
 checks=[]
 for off in [-1e-5,0,1e-5]:
  for sub in [6,12]:
   rr=digital(blocks,best['peak_V'],nh,sub,off);checks.append(rr);print('digital refined',rr,flush=True)
 Path('corrected_results.json').write_text(json.dumps(dict(analog=conv,analog_refined=metric(amp(r2[0],hold),amp(r2[1],hold)),digital_candidates=res,digital_checks=checks,scope='ground valley dressed spin only, fixed 24 orbital CI, phenomenological RC and DAC, no valley mixing/phonons'),indent=2))
