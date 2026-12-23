"""R10 dimensioned engineering vehicle; all outputs generated from design.json.
Scalar parallel-plate lateral slab benchmark and spectral package heat screen.
No external solver, no full 3D optical mode or process release.
"""
import csv,json,math,struct,datetime
from pathlib import Path
import numpy as np
from scipy.constants import c,mu_0,e,h
from scipy.optimize import brentq
from scipy.fft import dctn,idctn
from scipy.linalg import eigh_tridiagonal
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'data';F=ROOT/'fabrication';S=json.loads((F/'design.json').read_text());th=S['thz'];mi=S['midIR']
def csvwrite(path,rows):
 with path.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def grow(name,cfg,seq):
 rows=[];z=0
 def add(period,material,nm,doping,role):
  nonlocal z
  rows.append(dict(period=period,material=material,thickness_nm=nm,Si_nominal_cm3=doping,start_nm=round(z,8),end_nm=round(z+nm,8),role=role));z+=nm
 if name=='THz':
  add(0,'Al0.50Ga0.50As',200,0,'sacrificial etch stop');add(0,'GaAs',100,5e18,'growth-bottom contact, exposed after transfer')
 else:add(0,'In0.53Ga0.47As',500,4e16,'lower guide on InP')
 for p in range(1,cfg['repeat']+1):
  for mat,nm,nd in seq:add(p,mat,nm,nd,'active period')
 if name=='THz':add(0,'GaAs',100,5e18,'growth-top contact, receiver bond side')
 else:
  add(0,'In0.53Ga0.47As',500,4e16,'upper guide');add(0,'In0.52Al0.48As',2500,1e17,'upper cladding');add(0,'In0.53Ga0.47As',500,8e18,'cap')
 csvwrite(F/(name+'_epitaxy.csv'),rows);return dict(rows=len(rows),total_grown_nm=z,active_nm=sum(r['thickness_nm'] for r in rows if r['period']),sheet_cm2=sum(n*d*1e-7 for _,n,d in seq))
def slab(w,t,f,n,sigma,L):
 k0=2*np.pi*f/c;a=w/2;V=k0*a*np.sqrt(n*n-1);out=[]
 # lateral scalar TE slab bounded state, with PEC parallel plates extending over air
 for m in range(int(np.floor(2*V/np.pi))+1):
  lo=m*np.pi/2;hi=min(V,(m+1)*np.pi/2)
  if hi-lo<1e-10:continue
  u=brentq(lambda u:u-lo-np.arctan2(np.sqrt(max(0,V*V-u*u)),u),lo+1e-12,hi-1e-12)
  v=np.sqrt(V*V-u*u);beta=np.sqrt(k0*k0+(v/a)**2);sg=(-1)**m;Iin=a*(1+sg*np.sin(2*u)/(2*u));edge=np.cos(u)**2 if m%2==0 else np.sin(u)**2;Iout=a*edge/v;G=Iin/(Iin+Iout)
  # integral of |E'|^2 follows integration by parts for scalar slab
  deriv=k0*k0*(n*n*G+1-G)-beta*beta
  Rs=np.sqrt(np.pi*f*mu_0/sigma);alpha=2*Rs*(beta*beta+deriv)/(2*np.pi*f*mu_0*t*beta)/100
  R=((beta/k0-1)/(beta/k0+1))**2 # not actual subwavelength facet R
  am=-np.log(R)/L/100;threshold=(alpha+am)*beta/(k0*n*G)
  out.append(dict(mode=m,neff=beta/k0,Gamma=G,metal_modal_cm=alpha,scalar_fresnel_R=R,scalar_mirror_cm=am,scalar_material_threshold_cm=threshold,material_metal_cm=alpha*beta/(k0*n*G),dispersion_abs=abs(u-lo-np.arctan2(v,u))))
 return out
# Top-hat flux on an insulated-side receiver, exact separated slab Neumann/Dirichlet modes.
# Cell-centred DCT is the discrete lateral projection; continuous z transfer solution.
def substrate(w,L,sx,sy,H,k,N):
 # cell average footprint rather than pixel threshold
 def frac(n,b,a):
  x=np.arange(n)*b/n;return np.maximum(0,np.minimum(x+b/n,(b+a)/2)-np.maximum(x,(b-a)/2))/(b/n)
 q=frac(N,sx,w)[:,None]*frac(N,sy,L)[None,:]/(w*L) # W/m2 per W, integrate exactly
 assert abs(q.mean()*sx*sy-1)<1e-12
 lam=np.hypot(np.pi*np.arange(N)[:,None]/sx,np.pi*np.arange(N)[None,:]/sy);Z=np.empty_like(lam);Z[0,0]=H/k;mask=lam>0;Z[mask]=np.tanh(lam[mask]*H)/(k*lam[mask]);T=idctn(dctn(q,norm='ortho')*Z,norm='ortho');return float(T.max()),float(T.mean()),float(np.sum(T*q)*(sx/N)*(sy/N))
# one-sided column upper model for a pulsed ridge, active volumetric power & substrate column.
# top insulated, bottom bath, finite-volume mass matrix exact time evolution.
def pulse_column(t,H,kact,ks,Ca,Cs,rb,q,period,on,n1,n2):
 dz=np.r_[np.full(n1,t/n1),np.full(n2,H/n2)];k=np.r_[np.full(n1,kact),np.full(n2,ks)];cv=np.r_[np.full(n1,Ca),np.full(n2,Cs)]*dz
 r=dz[:-1]/(2*k[:-1])+dz[1:]/(2*k[1:]);r[n1-1]+=rb;g=1/r;gb=2*k[-1]/dz[-1];diag=np.r_[g,gb]+np.r_[0,g];diag/=cv;off=-g/np.sqrt(cv[:-1]*cv[1:]);lam,U=eigh_tridiagonal(diag,off);assert lam.min()>0
 f=np.r_[np.full(n1,q/t)*dz[:n1],np.zeros(n2)]/np.sqrt(cv);s=(U.T@f)/lam
 # exact periodic modal state at end of on pulse and start thereof
 end=s*(-np.expm1(-lam*on))/(-np.expm1(-lam*period));beg=end*np.exp(-lam*(period-on));tt=np.r_[np.linspace(0,on,25),on+np.geomspace(max(1e-12,(period-on)/1e6),period-on,40)] if period>on else np.array([on]);peak=-1
 for tm in tt:
  v=s+(beg-s)*np.exp(-lam*tm) if tm<=on else end*np.exp(-lam*(tm-on));peak=max(peak,float((U@v/np.sqrt(cv)).max()))
 # steady constant on solution and energy check; temporal sample max only
 stead=U@s/np.sqrt(cv);return dict(peak_sample_K=peak,steady_K=float(stead.max()),steady_heat_error_Wm2=float(abs(gb*stead[-1]-q)),exact_column_steady_upper_K=q*(t/(2*kact)+rb+H/ks),time_samples=len(tt))
# minimal GDSII rectangles, integer DBU=1 nm. separate cells per candidate, mask review only.
def gds(cells):
 def rec(t,d,b=b''):return struct.pack('>HBB',len(b)+4,t,d)+b
 def short(t,*v):return rec(t,2,struct.pack('>'+str(len(v))+'h',*v))
 def string(t,s):
  b=s.encode('ascii');return rec(t,6,b+b'\0'*(len(b)%2))
 def real8(x):
  exp=64
  while x>=1:x/=16;exp+=1
  while x<1/16:x*=16;exp-=1
  return bytes([exp])+int(x*2**56).to_bytes(7,'big')
 dt=[2026,12,3,0,0,0]*2;b=short(0,600)+short(1,*dt)+string(2,'QCL_R10_REVIEW')+rec(3,5,real8(.001)+real8(1e-9))
 for name,rects in cells.items():
  b+=short(5,*dt)+string(6,name)
  for layer,x0,y0,x1,y1 in rects:
   xy=[x0,y0,x1,y0,x1,y1,x0,y1,x0,y0];b+=rec(8,0)+short(13,layer)+short(14,0)+rec(16,3,struct.pack('>10i',*[round(v*1000) for v in xy]))+rec(17,0)
  b+=rec(7,0)
 return b+rec(4,0)
def mask():
 cells={};checks=[];rects=[]
 for i,(w,l) in enumerate([(14,250),*th['control_ridges_um'],(12,3000)]):
  mid=i==len(th['control_ridges_um'])+1;X=600 if mid else 750;Y=1800 if mid else 750
  # mask 1 ridge; 2 top metal; 3 carrier stripe and transverse fanout; 4 carrier pad; 5 die outline; 6 midIR passivation opening
  r=[(1,-w/2,-l/2,w/2,l/2),(2,-w/2+.5,-l/2,w/2-.5,l/2),(5,-X,-Y,X,Y)]
  if not mid:r += [(3,-w/2-3,-l/2,w/2+3,l/2),(3,w/2-1,-4,250,4),(4,200,-50,300,50),(7,-w/2-20,l/2+1,w/2+20,l/2+100),(7,-w/2-20,-l/2-100,w/2+20,-l/2-1)]
  else:r += [(6,-w/2+1,-l/2+5,w/2-1,l/2-5),(3,w/2-1,-8,250,8),(4,200,-50,300,50)]
  r += [(8,-X+20,-Y+20,X-20,Y-20),(9,-X+30,-Y+50,-X+70,-Y+54),(9,-X+48,-Y+32,-X+52,-Y+72)]
  name=('MIDIR' if mid else 'THZ')+f'_{w}x{l}';cells[name]=r
  for layer,x0,y0,x1,y1 in r:
   assert x1>x0 and y1>y0 and min(x0+X,y0+Y,X-x1,Y-y1)>=0
   rects.append(dict(cell=name,layer=layer,x0_um=x0,y0_um=y0,x1_um=x1,y1_um=y1))
  checks.append(dict(cell=name,width_um=w,length_um=l,top_metal_side_setback_um=.5,carrier_alignment_budget_um=.5,inside_die=True,rectangles=len(r)))
 (F/'QCL_R10_review.gds').write_bytes(gds(cells));csvwrite(F/'mask_rectangles.csv',rects);return checks
if __name__=='__main__':
 ep1=grow('THz',th,th['period']);ep2=grow('midIR',mi,[(('In0.52Al0.48As' if i%2==0 else 'In0.53Ga0.47As'),v,mi['sheet_doping_cm2']/(v*1e-7) if i+1==mi['doped_layer_index'] else 0) for i,v in enumerate(mi['growth_nm'])]);checks=mask();assert abs(ep1['active_nm']-7124.67)<1e-7 and abs(ep2['active_nm']-3588)<1e-7
 opt=[];thermal=[];pulse=[]
 for w,L in [(14,250),*th['control_ridges_um']]:
  for sigma in [1e7,2e7,4.1e7]:
   for f in [3.8e12,.016875*e/h,4.4e12]:
    for r in slab(w*1e-6,th['active_um']*1e-6,f,3.6,sigma,L*1e-6):opt.append(dict(width_um=w,length_um=L,sigma=sigma,f_THz=f/1e12,**r))
  for k in [20.,50.]:
   for N in [128,256,512]:
    R,mean,weighted=substrate(w*1e-6,L*1e-6,.0015,.0015,.00015,k,N);thermal.append(dict(width_um=w,length_um=L,k=k,N=N,R_peak_KW=R,R_mean_KW=mean,R_weighted_KW=weighted))
 for tag,cfg,kact,ks,Ca,Cs,rb,H in [('THz',th,3.,20.,4e5,4e5,5e-8,150e-6),('midIR',mi,20.,30.,1.2e6,1.2e6,5e-8,150e-6)]:
  t=cfg['active_um']*1e-6;A=cfg['width_um']*cfg['length_um']*1e-12;V=cfg['drive_compliance_V']
  # assume all chip power dissipates in active layer, conservative in the declared conduction model
  for J in [0.5,1,2,5]:
   q=J*1e7*V
   for on,period in [(100e-9,1e-3),(1e-6,1e-3),(10e-6,1e-3),(1e-3,1e-3)]:
    for n in [32,64,128]:
     r=pulse_column(t,H,kact,ks,Ca,Cs,rb,q,period,on,n,2*n);pulse.append(dict(tag=tag,J=J,on_s=on,period_s=period,n_active=n,I_A=J*1e7*A,Pin_W=q*A,**r))
 out=dict(epitaxy=[ep1,ep2],mask_checks=checks,scalar_optical=opt,receiver=thermal,pulse=pulse);(D/'r10_fabrication.json').write_text(json.dumps(out,indent=2));print('epitaxy',out['epitaxy'],'optical',len(opt),'thermal',len(thermal),'pulse',len(pulse));print('14x250 fundamental',*[r for r in opt if r['width_um']==14 and r['length_um']==250 and r['sigma']==2e7 and r['f_THz']==.016875*e/h/1e12]);print('5 kA pulse fine',*[r for r in pulse if r['J']==5 and r['n_active']==128]);
