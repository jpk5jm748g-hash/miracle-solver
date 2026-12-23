#!/usr/bin/env python3
"""V3 reproducible model checks. No external solver, material data or apparatus measurements."""
from pathlib import Path
import csv,json,math
import numpy as np
from scipy.linalg import expm
from scipy.constants import h,c,m_e,e
from scipy.integrate import quad
from scipy.special import gammaln
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; G=ROOT/'figures'
rng=np.random.default_rng(20261127); out={}
# Gaussian-forced harmonic modes, normalized time t/tau and omega*tau.
g=np.array([.15,.10,.20]); w=np.array([.5,1.,2.]); en=np.array([.2,1.5,12.]); branch=np.array([.01,.2,.8]); cost=np.array([1.,1.,2.])
a=-1j*np.sqrt(2*np.pi)*g*np.exp(-w*w/2)
an=np.array([-1j*quad(lambda x: gi*np.exp(-x*x/2)*np.cos(wi*x),-12,12,epsabs=1e-13)[0] for gi,wi in zip(g,w)])
mu=np.abs(a)**2; eta=float(np.exp(-sum(mu))); cc=float((mu*branch)@cost); eV=float(mu@en)
# Test Poisson score and refined flags for mu derivative.
mt=float(sum(mu)); mp=.13; phip=.7; n=np.arange(70); probs=np.exp(-mt+n*np.log(mt)-gammaln(n+1)); scores=mp*(n/mt-1)
fi=float(probs@(scores*scores)); exact=mp**2/mt; coeff=(exact+4*eta*phip**2/(1-eta))/cc
assert abs(fi-exact)<1e-14 and abs(probs.sum()-1)<1e-14
# Weyl loop finite oscillator verification on ground state (truncation not proof).
N=48; b=np.diag(np.sqrt(np.arange(1,N)),1); bd=b.T; vac=np.eye(N,dtype=complex)[:,0]
a0=.4+.1j; a1=.2+.5j
W=lambda z:expm(z*bd-z.conjugate()*b)
loop=W(a0)@W(a1)@W(-a0)@W(-a1)@vac; phase=2*np.imag(a0*a1.conjugate()); looperr=np.linalg.norm(loop-np.exp(1j*phase)*vac)
assert looperr<1e-12
out['harmonic']={'gaussian_integral_max_error':float(max(abs(a-an))),'mu_modes':mu.tolist(),'eta':eta,'mean_energy_eV':eV,'mean_irreversible_cost':cc,'poisson_score_FI':fi,'formula_FI':exact,'joint_direction_coefficient':coeff,'loop_phase_rad':phase,'loop_error':float(looperr),'loop_final_occupation':float(np.dot(np.arange(N),abs(loop)**2)),'assumed_costs':cost.tolist(),'assumed_branching':branch.tolist()}
# Exact infinite-dimensional paraxial theorem with bounded finite Fourier potentials.
# Numerical approximation on |kx|,|ky|<=M. All matrices Hermitian.
L=3; Q=2; R=.003; M=3; qs=[(1,0),(0,1)]; alpha=2*np.pi/L*(np.arange(L)+.5); beta=(alpha/np.pi-1)/2
sigma=3*np.sqrt(3)/(5*np.pi); eps=4*(Q*L)**1.5*R; lower=sigma-eps; contraction=eps/sigma
B=-1j*np.exp(1j*alpha[:,None]*(np.arange(L)+.5))*np.sinc(alpha[:,None]/(2*np.pi)); assert abs(np.linalg.svd(B,compute_uv=False)[-1]-sigma)<1e-14
# Solve for real and imaginary Fourier coefficients, both modes.
def build(M):
 ks=np.array([(x,y) for x in range(-M,M+1) for y in range(-M,M+1)]); dif=ks[:,None,:]-ks[None,:,:]; zero=int(np.where(np.all(ks==0,axis=1))[0][0]); shifts=[np.all(dif==q,axis=2).astype(float) for q in qs]; inds=[int(np.where(np.all(ks==q,axis=1))[0][0]) for q in qs]; diags=[np.pi*np.sum((ks+bb)**2,axis=1) for bb in beta]; return zero,shifts,inds,diags

def forward(x,M=M,cache={}):
 if M not in cache:cache[M]=build(M)
 zero,shifts,inds,diags=cache[M]; pots=[sum(x[l,k]*shifts[k]+x[l,k].conjugate()*shifts[k].T for k in range(Q)) for l in range(L)]; Y=[]
 for d in diags:
  v=np.eye(len(d),dtype=complex)[:,zero]
  for W0 in pots:
   ev,V=np.linalg.eigh(np.diag(d)+W0); v=V@(np.exp(-1j*ev)*(V.conj().T@v))
  Y.append(np.exp(1j*d[inds]*L)*v[inds])
 return np.array(Y)
x=rng.normal(size=(L,Q))+1j*rng.normal(size=(L,Q)); x*=.002/np.linalg.norm(x); clean=forward(x); noise=rng.normal(size=(L,Q))+1j*rng.normal(size=(L,Q)); noise*=1e-5/np.linalg.norm(noise); y=clean+noise

def reconstruct(y):
 z=np.zeros((L,Q),complex); hist=[]
 for k in range(18):
  z1=z+np.linalg.solve(B,y-forward(z)); z1*=min(1.,R/max(np.linalg.norm(z1),1e-100)); hist.append(float(np.linalg.norm(z1-z))); z=z1
 return z,hist
z,hist=reconstruct(clean); zn,histn=reconstruct(y)
A=2*np.sqrt(Q*L)*np.linalg.norm(x); tail=lambda A,n:2*A**n/math.factorial(n)/(1-A/(n+1))
trunc=tail(A,M+1)*np.sqrt(Q*L); actualdiff=float(np.linalg.norm(clean-forward(x,2))); tail2=tail(A,3)*np.sqrt(Q*L)
assert lower>0 and np.linalg.norm(z-x)<1e-12 and np.linalg.norm(zn-x)<np.linalg.norm(noise)/lower+2e-12 and actualdiff<=tail2+1e-12
# Independently sample pairwise lower/upper bounds, not a proof of uniformity.
rat=[]
for _ in range(20):
 xx=rng.normal(size=(2,L,Q))+1j*rng.normal(size=(2,L,Q)); xx*=R*.99/np.linalg.norm(xx,axis=(1,2))[:,None,None]; rat.append(float(np.linalg.norm(forward(xx[0])-forward(xx[1]))/np.linalg.norm(xx[0]-xx[1])))
assert min(rat)>=lower-1e-12
out['nonlinear']={'L':L,'Q':Q,'M':M,'R':R,'sigma_min':float(sigma),'derivative_remainder_bound':float(eps),'inverse_lower_bound':float(lower),'contraction':float(contraction),'noiseless_error':float(np.linalg.norm(z-x)),'noise_norm':float(np.linalg.norm(noise)),'noisy_error':float(np.linalg.norm(zn-x)),'projected_fixed_point_error_bound':float(np.linalg.norm(noise)/lower),'galerkin_amplitude_bound_at_M3':float(trunc),'M2_vs_M3_difference':actualdiff,'M2_tail_bound':float(tail2),'min_sampled_secant':min(rat),'max_sampled_secant':max(rat),'tilt_beta':beta.tolist(),'true_norm':float(np.linalg.norm(x))}
np.savez_compressed(D/'v3_nonlinear.npz',truth=x,clean=clean,noisy=y,recovered=z,recovered_noisy=zn,history=hist,history_noisy=histn,alpha=alpha,B=B)
fig,ax=plt.subplots(1,2,figsize=(8,3.2)); ax[0].plot(np.arange(1,19),np.maximum(hist,1e-17),'o-',ms=3,label='No noise'); ax[0].plot(np.arange(1,19),np.maximum(histn,1e-17),'s--',ms=3,label='Noise norm $10^{-5}$'); ax[0].set(yscale='log',xlabel='Iteration',ylabel='Update norm'); ax[0].legend(fontsize=8); ax[0].grid(alpha=.25)
xi=np.arange(L*Q); ax[1].plot(xi,x.real.ravel()*1e3,'o',label='True real'); ax[1].plot(xi,zn.real.ravel()*1e3,'+',ms=10,label='Recovered real'); ax[1].plot(xi,x.imag.ravel()*1e3,'s',label='True imag.'); ax[1].plot(xi,zn.imag.ravel()*1e3,'x',label='Recovered imag.'); ax[1].set(xlabel='Layer / mode coefficient',ylabel='Coefficient ($10^{-3}$)'); ax[1].legend(fontsize=7); fig.tight_layout(); fig.savefig(G/'v3_inverse.pdf'); plt.close(fig)
# Exact E-optimal integer example; analytic primal and dual certificate.
angles=np.pi*np.arange(3)/3; U=np.stack([np.cos(angles),np.sin(angles)],axis=1); f=np.array([2.,3.,4.]); costs=np.array([1.,2.,3.]); times=np.array([3.,4.,5.]); alloc=np.array([6,4,3]); J=f[:,None,None]*U[:,:,None]*U[:,None,:]; F=np.einsum('i,ijk->jk',alloc,J); dual=.5*np.eye(2); zdual=(23+49)/4; residue=np.einsum('ij,kji->k',dual,J)-(costs+times)/4; assert np.linalg.norm(F-18*np.eye(2))<1e-12 and max(abs(residue))<1e-14 and costs@alloc==23 and times@alloc==49
out['matrix_design']={'allocation':alloc.tolist(),'cost':float(costs@alloc),'time':float(times@alloc),'N':int(sum(alloc)),'F':F.tolist(),'primal_min_eigenvalue':float(np.linalg.eigvalsh(F)[0]),'dual_upper':zdual,'dual_residual':float(max(abs(residue)))}
# Ideal double 4f relay and explicit tolerances, not a ring field simulation.
K=200e3*e; lam=h*c/np.sqrt(K*(K+2*m_e*c*c)); focal=.025; q=1/50e-12; m=35; tolerance=.1; per=tolerance/m; k=2*np.pi/lam; u=(lam*q)**2
Dr=lambda l:np.array([[1.,l],[0.,1.]])
Lens=lambda f:np.array([[1.,0.],[-1/f,1.]])
relay=Dr(focal)@Lens(focal)@Dr(2*focal)@Lens(focal)@Dr(focal); assert np.linalg.norm(relay+np.eye(2))<1e-14
# Exact phase remainder for a single free drift at the specified transverse Fourier mode.
phase_rem=k*(8*focal)*u*u/(2*(1+np.sqrt(1-u))**2)
out['optics']={'wavelength_pm':float(lam*1e12),'f_mm':25.,'unfolded_path_mm':200.,'fourier_radius_mm':float(focal*lam*q*1e3),'fourier_paraxial_angle_mrad':float(lam*q*1e3),'relay_minus_I_residual':float(np.linalg.norm(relay+np.eye(2))),'two_relay_I_residual':float(np.linalg.norm(relay@relay-np.eye(2))),'pass_count':m,'wave_norm_budget':tolerance,'per_pass_budget':per,'defocus_only_pm':float(per/(np.pi*lam*q*q)*1e12),'Cs_only_nm':float(2*per/(np.pi*lam**3*q**4)*1e9),'uncorrected_free_200mm_phase_rad':float(phase_rem),'relative_path_only_fm':float(per/k*1e15)}
# A4 landscape-free optical prescription, unfolded coordinates, no claim of fabricated device.
fig,ax=plt.subplots(figsize=(8.2677,11.6929)); ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis('off'); ax.text(.5,.96,'Every-crossing relay: ideal paraxial prescription',ha='center',weight='bold',fontsize=14); ax.text(.5,.925,'200 keV  |  f = 25 mm  |  unfolded optical length = 200 mm',ha='center',fontsize=9)
for yy,sgn,num in [(0.75,'−I',1),(.47,'−I',2)]:
 xloc=np.array([.1,.3,.5,.7,.9]); ax.plot([.1,.9],[yy,yy],color='#44677e',lw=1.6); ax.text(.1,yy+.085,'Object' if num==1 else 'Image',ha='center',fontsize=8); ax.text(.9,yy+.085,'Image' if num==1 else 'Object',ha='center',fontsize=8); ax.text(.5,yy+.085,'Fourier plane',ha='center',fontsize=8); ax.text(.5,yy-.09,f'Relay {num}: {sgn} (image inversion)',ha='center',fontsize=9)
 for x0 in [.3,.7]: ax.plot([x0,x0],[yy-.045,yy+.045],lw=3,color='#187a72'); ax.text(x0,yy-.06,'lens',ha='center',fontsize=8)
 for x0 in [.1,.9]: ax.plot([x0,x0],[yy-.03,yy+.03],lw=2,color='#222222')
 ax.plot([.5,.5],[yy-.032,yy+.032],lw=2,color='#aa7435'); ax.text(.5,yy+.045,'pupil / phase',ha='center',fontsize=8)
 for x1,x2 in zip(xloc[:-1],xloc[1:]):ax.annotate('25 mm',xy=((x1+x2)/2,yy+.014),ha='center',fontsize=7)
ax.plot([.90,.975,.975],[.75,.75,.47],color='#555',lw=1.2); ax.annotate('',xy=(.9,.47),xytext=(.975,.47),arrowprops=dict(arrowstyle='->',color='#555',lw=1.2)); ax.text(.53,.61,'unfolded continuation',ha='center',fontsize=8,backgroundcolor='white')
ax.text(.5,.34,'Relay pair: (+I) at the next crossing',ha='center',weight='bold',fontsize=11); ax.text(.5,.305,'Fourier radius at 50 pm: %.3f mm  |  coherent aperture required'%(focal*lam*q*1e3),ha='center',fontsize=9)
for yy,label,detail in [(.235,'Sample / reference splitter','Same wave basis; calibrated path phase'),(.15,'Return transport and switching','Bends and fields must realize the relay transfer'),(.065,'Readout / energy filter','Track lost electrons and physical damage separately')]:
 ax.add_patch(FancyBboxPatch((.07,yy-.025),.86,.057,boxstyle='round,pad=.007',facecolor='#eef3f5',edgecolor='#667d88')); ax.text(.09,yy+.008,label,weight='bold',fontsize=9); ax.text(.09,yy-.012,detail,fontsize=8)
fig.savefig(G/'v3_every_pass_relay.pdf'); plt.close(fig)
(D/'verification_v3.json').write_text(json.dumps(out,indent=2)+'\n'); print(json.dumps(out,indent=2))
