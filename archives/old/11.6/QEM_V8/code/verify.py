#!/usr/bin/env python3
"""Reproducible synthetic tests, not material measurements. Run from any directory."""
from pathlib import Path
import csv,json
import numpy as np
from scipy.constants import h,c,m_e,e,physical_constants
from scipy.optimize import minimize,brentq,linprog
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; G=ROOT/'figures'; D.mkdir(exist_ok=True); G.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
def savefig(name):
    plt.savefig(G/(name+'.pdf'),bbox_inches='tight'); plt.close()
def csvout(name,headers,rows):
    with open(D/name,'w',newline='') as f: w=csv.writer(f);w.writerow(headers);w.writerows(rows)
def wavelength(kv):
    K=kv*1e3*e; return h*c/np.sqrt(K*(K+2*m_e*c*c))
def velocity(kv):
    gam=1+kv*1e3*e/(m_e*c*c); return c*np.sqrt(1-gam**-2)
def recoil(kv,A):
    K=kv*1e3*e; a=m_e*c*c; b=A*physical_constants['atomic mass constant'][0]*c*c
    return 2*b*K*(K+2*a)/((a+b)**2+2*b*K)/e
def phasefi(p,eta,m):
    s=eta**m; return 4*m*m*p*(1-p)*s/(1-p+p*s)
def cost(p,eta,m): return p*(-np.expm1(m*np.log(eta)))
def probs(phi,p,eta,m):
    s=eta**m; q=1-p+p*s; a=np.sqrt(p*(1-p)*s)
    return np.array([q/2+a*np.sin(m*phi),q/2-a*np.sin(m*phi),1-q])
def rho(phi,p,eta,m):
    s=eta**m; v=np.array([np.sqrt(1-p),np.sqrt(p*s)*np.exp(1j*m*phi),0]); r=np.outer(v,v.conj());r[2,2]=1-np.vdot(v,v).real;return r
def qfi(r,dr):
    vals,U=np.linalg.eigh(r); a=U.conj().T@dr@U; den=vals[:,None]+vals[None,:]; keep=den>1e-12
    return float(np.sum(2*abs(a[keep])**2/den[keep]))
def fft(a): return np.fft.fft2(a,axes=(-2,-1),norm='ortho')
def ifft(a): return np.fft.ifft2(a,axes=(-2,-1),norm='ortho')
def multislice(psi,phases,lam,dx,dz):
    q=np.fft.fftfreq(psi.shape[-1],dx); q2=q[:,None]**2+q[None,:]**2
    half=np.exp(-.5j*np.pi*lam*dz*q2)
    for phase in phases: psi=ifft(half*fft(ifft(half*fft(psi))*np.exp(1j*phase)))
    return psi
rng=np.random.default_rng(26011); summary={}; rows=[]; err_c=[];err_q=[];err_eta=[];gauge=[];ratio=[]
for eta in [.5,.8,.95,.99]:
 for p in [.02,.2,.5,.9]:
  for m in [1,2,5,10,40]:
   if eta**m<1e-9: continue
   f=phasefi(p,eta,m); d=cost(p,eta,m); eps=1e-6/max(m,1)
   b=probs(0,p,eta,m); db=(probs(eps,p,eta,m)-probs(-eps,p,eta,m))/(2*eps)
   fc=np.sum(db**2/b); fq=qfi(rho(0,p,eta,m),(rho(eps,p,eta,m)-rho(-eps,p,eta,m))/(2*eps))
   err_c.append(abs(fc-f)/max(1,f));err_q.append(abs(fq-f)/max(1,f))
   ratio.append((f/d)/(4*eta/(1-eta)**2));rows.append([eta,p,m,f,d,f/d,fc,fq])
  ep=1e-6; f_eta=qfi(rho(0,p,eta,1),(rho(0,p,eta+ep,1)-rho(0,p,eta-ep,1))/(2*ep)); err_eta.append(abs(f_eta-p/(eta*(1-eta)))/max(1,f_eta))
 for ph in [.0,.7]:
  V=np.array([[1,0],[0,np.sqrt(eta)*np.exp(1j*ph)],[0,np.sqrt(1-eta)*np.exp(-1j*eta/(1-eta)*ph)]],complex)
  Vd=np.array([[0,0],[0,1j*V[1,1]],[0,-1j*eta/(1-eta)*V[2,1]]]); gauge.append(np.linalg.norm(V.conj().T@Vd))
summary.update(fi_classical_rel=max(err_c),fi_quantum_rel=max(err_q),eta_qfi_rel=max(err_eta),kraus_gauge_residual=max(gauge),max_fraction_adaptive_bound=max(ratio))
assert max(err_c+err_q+err_eta)<1e-5 and max(gauge)<1e-12 and max(ratio)<=1+1e-12
csvout('fisher_checks.csv',['eta','p','passes','qfi','loss','qfi_per_loss','cfi_numeric','qfi_numeric'],rows)
xstar=brentq(lambda x:2*(-np.expm1(-x))-x,.001,3); summary['xstar']=xstar
cases=[]
fig,ax=plt.subplots(figsize=(6.5,3.4))
for eta in [.8,.95,.99]:
 m=np.arange(1,1001); f=phasefi(.5,eta,m); d=cost(.5,eta,m); r=f/d; ix=np.argmax(r); cases.append([eta,int(m[ix]),float(r[ix]),float(f[ix]),float(d[ix]),float(4*eta/(1-eta)**2)])
 ax.plot(m[:300],r[:300]/r[0],label=f'η = {eta:.2f}; m* = {m[ix]}')
ax.set(xlabel='Number of specimen passes',ylabel='Information per loss / single pass',xlim=(1,300));ax.set_xscale('log');ax.legend(frameon=False);ax.grid(alpha=.2);fig.tight_layout();savefig('multipass')
csvout('multipass_optima.csv',['eta','best_m_p_half','F_per_loss','F','loss','adaptive_upper_per_loss'],cases);summary['multipass_optima']=cases
# Integer design catalogue; all costs and inputs are synthetic, not hardware calibration.
eta=.95; opts=[]
for m in range(1,101):
 for p in [.05,.2,.5,.8]:
  s=eta**m; f=phasefi(p,eta,m)*.9*np.exp(-m*.012)**2
  opts.append([m,p,f,cost(p,eta,m),1+.04*m])
A=np.array(opts); budgets=np.array([12.,100.]); C=A[:,[3,4]].T
res=linprog(-A[:,2],A_ub=C,b_ub=budgets,bounds=(0,None),method='highs');assert res.success
# Dual for max; certify floating residual, not interval certified.
y=-res.ineqlin.marginals; gap=budgets@y+A[:,2]@(-res.x)
summary['lp']={'information':float(A[:,2]@res.x),'dual':y.tolist(),'gap':float(gap),'max_dual_violation':float(max(0,np.max(A[:,2]-C.T@y))),'costs':(C@res.x).tolist(),'active':[[int(A[i,0]),float(A[i,1]),float(res.x[i])] for i in np.where(res.x>1e-9)[0]]}
assert np.max(C@res.x-budgets)<1e-8 and gap<1e-7 and np.max(A[:,2]-C.T@y)<1e-8
csvout('design_catalogue.csv',['passes','p','detected_F','expected_loss','time_units','continuous_count'],[list(a)+[v] for a,v in zip(A,res.x)])
# Physical kinematics and optical scale.
kin=[]
for kv in [60,80,100,200,300]:
 lam=wavelength(kv); kin.append([kv,lam*1e12,velocity(kv)/c,lam/.025*1e12,lam/.05*1e12,recoil(kv,12),recoil(kv,16),recoil(kv,28)])
csvout('kinematics.csv',['keV','lambda_pm','v_over_c','lambda_over_25mrad_pm','lambda_over_50mrad_pm','Tmax_C_eV','Tmax_O_eV','Tmax_Si_eV'],kin);summary['kinematics']=kin
# Periodic thin phase object and multislice norm/plane-wave checks.
n=24; dx=.5e-10; lam=wavelength(200); yy,xx=np.mgrid[:n,:n]
def periodic_gauss(x,y,s):
 X=(xx-x+n/2)%n-n/2;Y=(yy-y+n/2)%n-n/2;return np.exp(-(X*X+Y*Y)/(2*s*s))
truth=.65*periodic_gauss(6,6,1.2)+.4*periodic_gauss(13,8,1.4)+.7*periodic_gauss(17,17,1.1)+.3*periodic_gauss(7,17,1.5);truth-=truth.mean()
plane=np.ones((n,n),complex)/n; dz=1e-9
out=multislice(plane,[truth/4]*4,lam,dx,dz); normerr=abs(np.vdot(out,out).real-1);emptyerr=np.max(abs(multislice(plane,[np.zeros_like(truth)]*4,lam,dx,dz)-plane)); summary.update(multislice_norm_err=normerr,empty_err=float(emptyerr)); assert normerr<1e-12 and emptyerr<1e-12
q=np.fft.fftfreq(n,dx);q2=q[:,None]**2+q[None,:]**2;chi=np.pi*lam*30e-9*q2;tem=abs(ifft(fft(out)*np.exp(-1j*chi)))**2*n*n
# Nonlinear phase-only ptychography: calibrated probes, noiseless and Poisson datasets.
probes=[]
for i in range(0,n,4):
 for j in range(0,n,4):
  pr=np.sqrt(periodic_gauss(j,i,2.5)).astype(complex);pr/=np.linalg.norm(pr);probes.append(pr)
P=np.array(probes);N=20000.;bg=.02
ftrue=fft(P*np.exp(1j*truth)); mu=N*abs(ftrue)**2+bg;counts=rng.poisson(mu)
# Normalization by total incident count keeps gradient numerically well scaled.
def objective(z,obs):
 ph=z.reshape(n,n);ph=ph-ph.mean();psi=P*np.exp(1j*ph);f=fft(psi);pred=N*abs(f)**2+bg
 val=np.sum(pred-obs*np.log(pred))/(N*len(P));adj=ifft((1-obs/pred)*f);grad=2*np.sum(np.imag(np.conj(psi)*adj),axis=0)/len(P);grad-=grad.mean();return val,grad.ravel()
z=rng.normal(0,.03,n*n);d=rng.normal(size=n*n);d/=np.linalg.norm(d);ep=1e-5;val,g=objective(z,mu); fd=(objective(z+ep*d,mu)[0]-objective(z-ep*d,mu)[0])/(2*ep);summary['ptycho_gradient_abs_err']=float(abs(fd-g@d));assert abs(fd-g@d)<1e-7
rec=[]
for label,obs in [('noiseless',mu),('poisson',counts)]:
 opt=minimize(objective,np.zeros(n*n),args=(obs,),jac=True,method='L-BFGS-B',options={'maxiter':350,'ftol':1e-14,'gtol':1e-9,'maxcor':15});ph=opt.x.reshape(n,n);ph-=ph.mean();rmse=np.sqrt(np.mean((ph-truth)**2));summary['ptycho_'+label]={'rmse_rad':float(rmse),'iterations':int(opt.nit),'success':bool(opt.success),'gradient_inf':float(np.max(abs(opt.jac)))};rec.append(ph)
assert summary['ptycho_noiseless']['rmse_rad']<.01 and summary['ptycho_poisson']['rmse_rad']<.15
np.savez_compressed(D/'synthetic_imaging.npz',truth=truth,probes=P,expected=mu,counts=counts,rec_noiseless=rec[0],rec_poisson=rec[1],tem=tem,exit_wave=out,dx_m=dx,lambda_m=lam,seed=26011)
fig,axs=plt.subplots(1,4,figsize=(8,2.4),layout='constrained'); vmin=truth.min();vmax=truth.max()
for ax,z,l in zip(axs,[truth,rec[0],rec[1],tem],['True phase','Noiseless fit','Poisson fit','Defocused TEM']):
 im=ax.imshow(z,cmap='viridis' if l!='Defocused TEM' else 'gray',**({'vmin':vmin,'vmax':vmax} if l!='Defocused TEM' else {}));ax.set_title(l,fontsize=8);ax.set_xticks([]);ax.set_yticks([]);fig.colorbar(im,ax=ax,shrink=.65,location='bottom',pad=.03)
savefig('reconstruction')
# Gauge-quotient Jacobian rank for known-probe phase imaging at truth, using analytic derivative.
# build whitened finite differences; includes reference global phase null.
J=[]
for j in range(n*n):
 d=np.zeros((n,n));d.flat[j]=1; df=fft(1j*P*np.exp(1j*truth)*d);der=2*N*np.real(np.conj(ftrue)*df);J.append((der/np.sqrt(mu)).ravel())
J=np.array(J).T; gram=J.T@J; ev=np.linalg.eigvalsh(gram); summary['ptycho_rank']={'n':n*n,'rank':int(np.sum(ev>ev[-1]*1e-10)),'min_positive_eig':float(ev[1]),'max_eig':float(ev[-1]),'gauge_residual':float(np.linalg.norm(J@np.ones(n*n)))}
assert summary['ptycho_rank']['rank']==n*n-1
np.save(D/'fisher_eigenvalues.npy',ev)
# Zeno binary discrimination; ideal opaque target, fixed total rotation.
zz=[]
for m in [1,2,5,10,20,50,100,1000]:
 damage=-np.expm1(2*m*np.log(abs(np.cos(np.pi/(2*m))))) if m>1 else 1.;zz.append([m,damage,1-damage])
csvout('zeno.csv',['passes','absorption_opaque','correct_no_absorption_opaque'],zz)
# Engineering functional block diagram: explicit sample/reference arms and return path.
fig,ax=plt.subplots(figsize=(7,7.5));ax.set(xlim=(0,10),ylim=(0,11));ax.axis('off')
def box(x,y,w,h,t,fc='#edf4f8'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.05',facecolor=fc,edgecolor='#28465c',lw=1.15));ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8.1)
def arrow(x,y,u,v,style='-',color='#28465c',rad=0):
 ax.add_patch(FancyArrowPatch((x,y),(u,v),arrowstyle='-|>',mutation_scale=12,color=color,lw=1.2,linestyle=style,connectionstyle=f'arc3,rad={rad}'))
box(3.25,9.7,3.5,.75,'FEG / monochromator\n60–300 keV selectable');box(3.25,8.35,3.5,.75,'Condenser / aberration correction\ncalibrated illumination');arrow(5,9.7,5,9.1)
box(3.25,7.05,3.5,.7,'Injection gate / two-state coupler');arrow(5,8.35,5,7.75)
box(.5,5.35,3.6,1,'Reference arm\nphase bias + path exchange');box(5.9,5.35,3.6,1,'Sample arm\nobjective + specimen + energy filter','#fff1dc');arrow(4.35,7.05,2.3,6.35);arrow(5.65,7.05,7.7,6.35)
box(3.25,3.95,3.5,.75,'Recombine / image relay\nround-trip phase stabilization');arrow(2.3,5.35,4.35,4.7);arrow(7.7,5.35,5.65,4.7)
box(3.25,2.7,3.5,.65,'Switch: continue or extract');arrow(5,3.95,5,3.35)
arrow(3.25,3.025,.35,3.025,'--','#287c75');arrow(.35,3.025,.35,7.4,'--','#287c75');arrow(.35,7.4,3.25,7.4,'--','#287c75');ax.text(.47,4.1,'return / imaging relay',rotation=90,ha='left',va='center',fontsize=7.5,color='#287c75')
box(3.25,1.45,3.5,.65,'Detector ports / 4D-STEM / EELS');arrow(5,2.7,5,2.1)
box(3.25,.25,3.5,.65,'Dose ledger + inverse solver');arrow(5,1.45,5,.9);box(7.4,2.7,2.1,.65,'Interlock / timing');arrow(7.4,3.02,6.75,3.02,':');ax.text(5,10.75,'Four-geometry electron-optical architecture',ha='center',fontsize=11,weight='bold');ax.text(5,.02,'Functional layout, not a dimensioned or field-solved fabrication drawing.',ha='center',fontsize=7,color='#555');savefig('architecture')
# Neutral periodic electrostatic model: smoothed nuclear/electron densities, not DFT.
from scipy.constants import epsilon_0,hbar
ng=32; dx3=.25e-10; L=ng*dx3; zz3,yy3,xx3=np.mgrid[:ng,:ng,:ng]; rr2=((xx3-ng/2)**2+(yy3-ng/2)**2+(zz3-ng/2)**2)*dx3**2
nuc=np.exp(-rr2/(2*(.20e-10)**2)); cloud=np.exp(-rr2/(2*(.65e-10)**2)); charge=6*e*(nuc/nuc.sum()-cloud/cloud.sum())/dx3**3
kg=2*np.pi*np.fft.fftfreq(ng,dx3); k2=kg[:,None,None]**2+kg[None,:,None]**2+kg[None,None,:]**2
rhat=np.fft.fftn(charge); vhat=np.zeros_like(rhat); mask=k2>0; vhat[mask]=rhat[mask]/(epsilon_0*k2[mask]); volt=np.fft.ifftn(vhat).real
poisson_err=np.linalg.norm((epsilon_0*k2*vhat-rhat).ravel())/np.linalg.norm(rhat.ravel()); sigma=e/(hbar*velocity(200)); phase3=sigma*volt*dx3
psi3=multislice(np.ones((ng,ng),complex)/ng,phase3,lam,dx3,dx3); diffraction=abs(fft(psi3))**2
summary['periodic_poisson']={'relative_residual':float(poisson_err),'net_charge_C':float(charge.sum()*dx3**3),'phase_rms_rad':float(np.std(phase3.sum(axis=0))),'diffraction_norm_error':float(abs(diffraction.sum()-1))}
assert poisson_err<1e-12 and abs(diffraction.sum()-1)<1e-12
np.savez_compressed(D/'periodic_scattering.npz',charge_C_m3=charge,potential_V=volt,phase_rad=phase3,diffraction=diffraction,dx_m=dx3)
# Orthographic periodic Fourier slices of the synthetic 3D potential. All three Cartesian
# projection planes are measured; other modes are unobserved. Full Fourier set is a control.
mask3=np.zeros((ng,ng,ng),bool);mask3[0,:,:]=True;mask3[:,0,:]=True;mask3[:,:,0]=True
ff=np.fft.fftn(volt,norm='ortho');limited=np.fft.ifftn(ff*mask3,norm='ortho').real;full=np.fft.ifftn(ff,norm='ortho').real
rank3=int(mask3.sum());null3=ng**3-rank3;summary['tomography']={'real_dof':ng**3,'rank_three_axes':rank3,'nullity':null3,'limited_relative_error':float(np.linalg.norm(limited-volt)/np.linalg.norm(volt)),'full_relative_error':float(np.linalg.norm(full-volt)/np.linalg.norm(volt))}
assert rank3==ng**3-(ng-1)**3 and summary['tomography']['full_relative_error']<1e-12
np.savez_compressed(D/'tomography.npz',measured_frequency_mask=mask3,limited_reconstruction_V=limited,full_reconstruction_V=full)
fig,axs=plt.subplots(1,3,figsize=(6.7,2.5),layout='constrained')
for ax,z,t in zip(axs,[volt[ng//2],limited[ng//2],np.log10(np.maximum(np.fft.fftshift(diffraction),1e-14))],['Potential slice (V)','3-view reconstruction (V)','Log diffraction intensity']):
 im=ax.imshow(z,cmap='viridis');ax.set_title(t,fontsize=8);ax.set_xticks([]);ax.set_yticks([]);fig.colorbar(im,ax=ax,shrink=.8)
savefig('scattering')

# Nominal layout only. A sector bend field and straight-ray transfer matrix are calculated,
# but transverse bend matching and electrode field maps are explicitly unvalidated.
from matplotlib.patches import Arc
K=200e3*e; radius=.05; straight=.20; path=2*straight+2*np.pi*radius; momentum=np.sqrt(K*(K+2*m_e*c*c))/c; bendB=momentum/(e*radius); tof=path/velocity(200); f=.05
Dmat=lambda d:np.array([[1.,d],[0,1.]])
Lmat=lambda f:np.array([[1.,0],[-1/f,1.]])
relay=Dmat(f)@Lmat(f)@Dmat(2*f)@Lmat(f)@Dmat(f)
qtarget=20e9; phase_tol=np.sqrt(-2*np.log(.9)); dfmax=phase_tol/(np.pi*lam*qtarget**2)
summary['nominal_optics']={'B_T':float(bendB),'loop_length_m':float(path),'time_ns':float(tof*1e9),'relay_matrix':relay.tolist(),'focus_rms_max_nm_at_20_per_nm':float(dfmax*1e9),'per_pass_correlated_phase_rms_max_rad_m37':float(phase_tol/37),'per_pass_independent_phase_rms_max_rad_m37':float(phase_tol/np.sqrt(37))}
assert np.linalg.norm(relay+np.eye(2))<1e-12
fig,ax=plt.subplots(figsize=(7.5,4.7));ax.set_aspect('equal');ax.set(xlim=(-80,280),ylim=(-100,105));ax.axis('off')
ax.plot([0,200],[50,50],color='#28465c',lw=2);ax.plot([0,200],[-50,-50],color='#28465c',lw=2)
ax.add_patch(Arc((0,0),100,100,theta1=90,theta2=270,color='#287c75',lw=2));ax.add_patch(Arc((200,0),100,100,theta1=-90,theta2=90,color='#287c75',lw=2))
for y in [50,-50]:
 for x in [50,150]:
  ax.plot([x,x],[y-10,y+10],color='#bc6928',lw=2.6);ax.text(x,y+(16 if y>0 else -19),'L',ha='center',fontsize=9)
for x,y,u,v in [(72,50,112,50),(130,-50,90,-50),(250,13,250,-13),(-50,-13,-50,13)]:arrow(x,y,u,v)
ax.scatter([0,200],[50,50],marker='s',s=55,color='#b54e43',zorder=5);ax.text(0,66,'Coupler / gate',ha='center',fontsize=8);ax.text(200,66,'Specimen image plane',ha='center',fontsize=8)
ax.text(100,79,'Straight imaging relay: 4f = 200 mm',ha='center',fontsize=9);ax.annotate('',(0,92),(200,92),arrowprops={'arrowstyle':'<->','color':'#333'});ax.text(100,94,'200 mm',ha='center',va='bottom',fontsize=8)
ax.annotate('',(200,0),(250,0),arrowprops={'arrowstyle':'<->','color':'#333'});ax.text(225,5,'R = 50 mm',ha='center',fontsize=8)
ax.text(100,0,f'200 keV | B = {bendB*1e3:.2f} mT nominal\nRound trip {path*1e3:.2f} mm | {tof*1e9:.3f} ns\nMatched sector-bend optics required',ha='center',va='center',fontsize=9)
ax.text(100,-78,'Return relay: two f = 50 mm thin lenses, each straight has M = −I',ha='center',fontsize=8)
ax.text(100,-94,'Nominal centerline and ideal first-order relay; no validated fringe fields or HV assembly.',ha='center',fontsize=7,color='#555');savefig('nominal_layout')

# Asymptotically sharp adaptive upper bound: truncated geometric Dicke-number input.
from scipy.stats import binom
sharp=[]
for et in [.8,.95,.99]:
 for r,Nq in [(.8,160),(.95,600),(.99,2000)]:
  nvec=np.arange(Nq+1,dtype=float); prior=(1-r)*r**nvec/(1-r**(Nq+1)); EN=float(prior@nvec); condvar=0.
  for start in range(0,Nq+1,64):
   kk=np.arange(start,min(start+64,Nq+1))[:,None];joint=binom.pmf(kk,nvec[None,:],1-et)*prior[None,:]
   w=joint.sum(axis=1); first=joint@nvec; sec=joint@(nvec*nvec); keep=w>0;condvar+=float(np.sum(sec[keep]-first[keep]**2/w[keep]))
  rr=4*condvar/((1-et)*EN); asym=4*et/((1-et)*(1-r*et)); upper=4*et/(1-et)**2
  sharp.append([et,r,Nq,rr,asym,upper,rr/upper]); assert rr<=upper*(1+1e-9) and abs(rr-asym)/asym<1e-5
csvout('entangled_sharpness.csv',['eta','geometric_r','N','F_per_loss','untruncated_formula','universal_upper','fraction_upper'],sharp);summary['sharpness']=sharp

with open(D/'verification.json','w') as f: json.dump(summary,f,indent=2)
print(json.dumps(summary,indent=2))
