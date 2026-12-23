"""R05 reduced beam and multimode cavity benchmark, SI; synthetic inputs only."""
import json,math,sys,platform
from pathlib import Path
import numpy as np
import scipy
from scipy.special import gamma,gammainc
from scipy.optimize import brentq
from scipy.fft import fft2,ifft2,fftfreq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import r03_solver as r
A=.024; W=.0072; P0=1550.; C=.012; PIN=20.; D=1.; M=r.M

def shape(a,w,n=40,mode='gauss',order=1):
 s=1/(2*order); norm=2*w*2**(-s)*gamma(1+s)
 if mode=='gauss':
  z,v=np.polynomial.legendre.leggauss(n);x=z*a/2;v=v*a/2;g=np.exp(-2*(abs(x)/w)**(2*order))/norm;area=v[:,None]*v[None,:]
 else:
  edges=np.linspace(-a/2,a/2,n+1);F=.5*np.sign(edges)*gammainc(s,2*(abs(edges)/w)**(2*order));g=np.diff(F)/(a/n);area=np.full((n,n),(a/n)**2)
 return g[:,None]*g[None,:],area

def beam_scan():
 rows=[]
 for m in [1,2,3,4,6]:
  for w in np.linspace(.006,.0115,12):
   f,v=shape(A,w,64,mode="cell",order=m)
   T=brentq(lambda T:r.optimal(T,f,v)['optical_lift_W']-r.loads(T,A),76,110,xtol=1e-7);q=r.optimal(T,f,v);rows.append(dict(order=m,w_m=w,T_K=T,**q))
 ref=[]
 for m in [1,2,3,4,6]:
  z=min([x for x in rows if x['order']==m],key=lambda x:x['T_K']);w=z['w_m'];f,v=shape(A,w,160,mode="cell",order=m);T=brentq(lambda T:r.optimal(T,f,v)['optical_lift_W']-r.loads(T,A),76,110);ref.append(dict(order=m,w_m=w,T_K=T,**r.optimal(T,f,v)))
 best=min(ref,key=lambda x:x['T_K']);orig=r.shape;r.shape=lambda a,w,n=40,mode='gauss':shape(a,w,n,mode,order=best['order']);field=[]
 for N,Nz in [(12,6),(24,12),(48,24)]:
  q,T=r.three_d(A,best['w_m'],best['P0_W'],N,Nz,best['T_K']);field.append(q)
 r.shape=orig
 fig,ax=plt.subplots(figsize=(6.3,3.5))
 for m in [1,2,3,4,6]:
  z=[a for a in rows if a['order']==m];ax.plot([a['w_m']*1e3 for a in z],[a['T_K'] for a in z],label=f'm={m}')
 ax.set(xlabel='Profile scale (mm)',ylabel='Optimized isothermal equilibrium (K)');ax.legend(ncol=3,fontsize=8);ax.grid(alpha=.25);fig.tight_layout();fig.savefig('r05_beams.pdf');plt.close(fig)
 out=dict(rows=rows,refined=ref,best=best,thermal=field);Path('r05_beam_results.json').write_text(json.dumps(out,indent=2)+'\n');print('beam best',best['order'],best['w_m'],best['T_K'],best['P0_W'],flush=True);print('thermal',[(q['N'],q['Tmean_K']) for q in field],flush=True)
 return out

def cavity(N,T,order=1,w=W,pin=PIN,steps=2600,initial=None):
 span=.064;dx=span/N;x=(np.arange(N)-N//2+.5)*dx;rr=x[:,None]**2+x[None,:]**2;mask=(abs(x[:,None])<A/2)&(abs(x[None,:])<A/2)
 zR=np.pi*W**2/r.LAM;foc=(zR*zR+(D/2)**2)/D;lens=np.exp(-1j*np.pi*rr/(r.LAM*foc));ff=fftfreq(N,dx);k0=2*np.pi/r.LAM;kperp=(2*np.pi)**2*(ff[:,None]**2+ff[None,:]**2);assert np.max(kperp)<k0*k0
 kz=-kperp/(np.sqrt(k0*k0-kperp)+k0);H=np.exp(1j*kz*D/2)
 def power(E):return float(np.sum(abs(E)**2)*dx*dx)
 def inner(E,F):return np.sum(E.conj()*F)*dx*dx
 def prop(E):return ifft2(H*fft2(E))
 def U(E):return prop(lens*prop(E))
 g=np.exp(-((abs(x[:,None])/w)**(2*order)+(abs(x[None,:])/w)**(2*order)));g=g/math.sqrt(power(g));phase=-np.angle(inner(g,U(g)));phasefac=np.exp(1j*phase);retfac=math.sqrt((1-C)*(1-M));drive=math.sqrt(C*pin)*g
 # Radial attenuation is bounded by the amplitude-flow Lipschitz estimate; see manuscript.
 def screen(E,ledger=False):
  I=abs(E[mask])**2;J,Ra,Ba=r.propagate(I,T,r.L);E1=np.zeros_like(E);E1[mask]=E[mask]*np.sqrt(np.divide(J,I,out=np.ones_like(J),where=I>0));return (E1,float(Ra.sum()*dx*dx),float(Ba.sum()*dx*dx)) if ledger else E1
 def F(E):return phasefac*retfac*U(screen(E))+drive
 E=math.sqrt(P0)*g if initial is None else initial.copy()
 for i in range(steps):
  En=F(E);res=math.sqrt(power(En-E));E=En
  if res<1e-8:break
 a,_=r.apar(T); Lbound=retfac*math.exp(max(0,float(a)/8-r.B0)*r.L/2); assert Lbound<1
 residual=math.sqrt(power(F(E)-E));E1,Ra,Ba=screen(E,True);warm=phasefac*math.sqrt(1-M)*U(E1);reflected=math.sqrt(1-C)*math.sqrt(pin)*g-math.sqrt(C)*warm;P=power(E);clip=power(E[~mask]);mirror=M*power(E1);Rf=power(reflected);net=r.GOPT*Ra-Ba-r.loads(T,A)
 target=math.sqrt(P0)*g;targetback=phasefac*retfac*U(screen(target));dr=power(target-targetback)/C;proj=abs(inner(g,targetback))**2;pr=abs(math.sqrt(P0)-inner(g,targetback))**2/C;orth=power(targetback)-proj
 result=dict(N=N,T_K=T,order=order,w_m=w,span_m=span,dx_m=dx,phase_rad=phase,rayleigh_m=zR,effective_focal_length_m=foc,roundtrip_gouy_rad=2*math.atan(D/(2*zR)),input_W=pin,circulation_W=P,active_W=Ra,background_W=Ba,clip_W=clip,mirror_W=mirror,reflected_W=Rf,net_W=net,optical_lift_W=r.GOPT*Ra-Ba,heat_W=r.loads(T,A),whole_ledger_residual_W=abs(pin-Ra-Ba-clip-mirror-Rf),iterations=i+1,residual_sqrtW=residual,approx_amplitude_error_estimate_sqrtW=residual/(1-Lbound),Lipschitz_bound=Lbound,modal_overlap=abs(inner(g,E))**2/P,restore_arbitrary_drive_W=dr,projected_drive_W=pr,orthogonal_restore_cost_W=orth/C,mode_restore_identity_residual_W=abs(dr-pr-orth/C))
 assert result['whole_ledger_residual_W']<1e-5 and result['mode_restore_identity_residual_W']<1e-8
 print('multimode',N,T,order,P,net,dr,residual,flush=True);return result,E,g,dx

def delay_heat():
 amax=math.sqrt((1-C)*(1-M));gain=(1-amax)/2;z=amax+gain;ds=[]
 for d in [0,1,3,10,30,100]:
  pol=np.zeros(d+2);pol[0]=1;pol[1]-=amax;pol[-1]+=gain;rho=float(np.max(abs(np.roots(pol))));ds.append(dict(delay=d,spectral_radius=rho,block_contraction=z,guaranteed_per_sample=z**(1/(d+1))));assert rho<1
 f,v=r.shape(A,W,64);table=[];q=.999;E=r.Ef/r.Ep
 for T in [78.1,79,80,85,90,100,120,150,300]:
  p=r.ledger(P0,T,f,v);H=r.loads(T,A);ar=p['active_W'];b=p['background_W'];loss=p['clip_W']+p['orthogonal_W']+p['mirror_W'];base=p['optical_lift_W']-H;need=(1+(b+H)/ar)/E;e_min=need*(1-q)/(q*(1-need)) if need<1 else None;budget=base/(p['fluorescence_W']+loss);table.append(dict(T_K=T,net_W=base,eta_required=need,escape_required=e_min,allowable_optical_return_fraction=budget,incident_W=p['incident_W']))
 kB=1.380649e-23;mw=18.01528*1.66053906660e-27;area=2*A*A+4*A*r.L;Lsub=2.83e6;Tg=300.;coef=area*Lsub*math.sqrt(mw/(2*np.pi*kB*Tg));water=dict(area_m2=area,latent_W_per_Pa=coef,water_partial_pressure_for_0p1mW_latent_Pa=.0001/coef,ice_growth_m_per_hour_at_1e_6Pa=1e-6*math.sqrt(mw/(2*np.pi*kB*Tg))*3600/917,scope='direct latent heat only; optical ice absorption separate')
 out=dict(gain=gain,amax=amax,delays=ds,thermal_return=table,water=water);Path('r05_robust.json').write_text(json.dumps(out,indent=2)+'\n');return out

def modes():
 best=json.loads(Path('r05_beam_results.json').read_text())['best'];rows=[]
 for N,T,m,w in [(96,80,1,W),(160,80,1,W),(256,80,1,W),(160,100,1,W),(160,80,best['order'],best['w_m'])]:
  z,E,g,dx=cavity(N,T,m,w);rows.append(z);Path('r05_modes.json').write_text(json.dumps(rows,indent=2)+'\n')
 n=E.shape[0];x=(np.arange(n)-n//2+.5)*dx*1000;fig,axs=plt.subplots(1,2,figsize=(7,3.6))
 for ax,im,title in zip(axs,[abs(g)**2/np.max(abs(g)**2),abs(E)**2/np.max(abs(E)**2)],['Injected profile','Steady intracavity intensity']):
  h=ax.imshow(im,extent=[x[0],x[-1],x[0],x[-1]],origin='lower',vmin=0,vmax=1);ax.set(xlim=(-16,16),ylim=(-16,16),xlabel='x (mm)',ylabel='y (mm)',title=title)
 fig.subplots_adjust(wspace=.36,right=.85);fig.colorbar(h,cax=fig.add_axes([.88,.19,.025,.65]),label='Normalized intensity');fig.savefig('r05_modes.pdf');plt.close(fig)

if __name__=='__main__':
 import sys
 if 'beam' in sys.argv:beam_scan()
 elif 'modes' in sys.argv:modes()
 else:delay_heat();print('robust checks complete')
