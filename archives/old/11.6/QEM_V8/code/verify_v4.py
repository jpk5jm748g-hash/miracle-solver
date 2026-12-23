#!/usr/bin/env python3
"""Synthetic/exact-rational V4 certificates. No specimen measurements or external solver."""
from pathlib import Path
from fractions import Fraction as F
from math import comb, log, ceil, sqrt
import json,csv
import numpy as np
from scipy.optimize import minimize, linprog
from scipy.linalg import expm, eigh
from scipy.integrate import solve_ivp
from scipy.constants import c,e,m_e,physical_constants
from scipy.stats import chi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; D=R/'data'; G=R/'figures'; rng=np.random.default_rng(20261129)
out={}
# Exact binomial-likelihood finite-resource optimum certificates; rational feasible probabilities.
rows=[]; states={}
for N in (8,16,32,64):
 for eta in (F(4,5),F(19,20),F(99,100)):
  mu=F(N,2); n=np.arange(N+1,dtype=float); M=[[F(comb(j,k))*(1-eta)**k*eta**(j-k) if k<=j else F(0) for j in range(N+1)] for k in range(N+1)]; B=np.array(M,float)
  def fg(p):
   P=B@p; v=B@(p*n); a=np.divide(v,P,out=np.zeros_like(v),where=P>0); risk=np.sum(B*(n[None,:]-a[:,None])**2,axis=0); return risk@p,risk,a
  res=minimize(lambda p:-fg(p)[0]/N**2,np.ones(N+1)/(N+1),jac=lambda p:-fg(p)[1]/N**2,method='SLSQP',bounds=[(0,1)]*(N+1),constraints=[{'type':'eq','fun':lambda p:p.sum()-1,'jac':lambda p:np.ones_like(p)},{'type':'ineq','fun':lambda p:float(mu)-p@n,'jac':lambda p:-n}],options={'ftol':1e-13,'maxiter':2000})
  p=np.maximum(res.x,0); p/=p.sum(); den=10**10; pr=[F(int(np.floor(x*den)),den) for x in p]; pr[0]+=1-sum(pr); mean=sum(j*x for j,x in enumerate(pr));
  if mean>mu: # exact repair: dilute all nonzero occupancies with vacuum
   fac=mu/mean; pr=[x*fac for x in pr]; pr[0]+=1-sum(pr)
  mean=sum(j*x for j,x in enumerate(pr)); assert sum(pr)==1 and min(pr)>=0 and mean<=mu
  P=[sum(M[k][j]*pr[j] for j in range(N+1)) for k in range(N+1)]; v=[sum(M[k][j]*pr[j]*j for j in range(N+1)) for k in range(N+1)]
  a=[v[k]/P[k] if P[k] else F(k) for k in range(N+1)]; lower=4*(sum(j*j*pr[j] for j in range(N+1))-sum(vv*vv/pp for vv,pp in zip(v,P) if pp));
  # Quantize a for tractable exact verification; optimize lambda numerically, verify dual exactly.
  ar=[F(round(float(x)*10**8),10**8) for x in a]; risk=[sum(M[k][j]*(j-ar[k])**2 for k in range(j+1)) for j in range(N+1)]
  lp=linprog([float(mu),1],A_ub=np.stack([-n,-np.ones_like(n)],axis=1),b_ub=-np.array(risk,float),bounds=[(0,None),(None,None)],method='highs'); assert lp.success
  lam=F(round(lp.x[0]*10**8),10**8); lam=max(lam,F(0)); dual=4*(lam*mu+max(risk[j]-lam*j for j in range(N+1))); assert dual>=lower
  assert lower>=0 and (dual-lower)/max(lower,F(1))<F(1,1000), (N,eta,float(dual-lower),res.message)
  asym=4*float(eta)*float(mu)/(1-float(eta)); row={'N':N,'eta':float(eta),'mean_sample':float(mean),'F_lower':float(lower),'F_upper':float(dual),'exact_gap':float(dual-lower),'asymptotic_bound_at_budget':asym,'fraction_of_bound':float(lower)/asym,'product_balanced_F':N*2*float(eta)/(1+float(eta)),'solver_success':bool(res.success)}; rows.append(row)
  states[f'{N}_{eta}']={'eta':str(eta),'budget':str(mu),'p':[str(x) for x in pr],'a':[str(x) for x in ar],'lambda':str(lam),'lower_exact':str(lower),'upper_exact':str(dual)}
with open(D/'v4_finite_optima.csv','w') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
(D/'v4_rational_certificates.json').write_text(json.dumps(states,indent=2));out['finite_quantum']={'cases':rows,'largest_relative_gap':max(r['exact_gap']/r['F_lower'] for r in rows)}
fig,ax=plt.subplots(figsize=(6.7,3.7));
for eta in (.8,.95,.99):
 rr=[x for x in rows if x['eta']==eta];ax.plot([x['N'] for x in rr],[x['fraction_of_bound'] for x in rr],'o-',label=f'Survival {eta:g}')
ax.set(xlabel='Available electron mode qubits',ylabel='Fraction of asymptotic cost bound',ylim=(0,1.03));ax.grid(alpha=.3);ax.legend();fig.tight_layout();fig.savefig(G/'v4_finite_optima.pdf');plt.close(fig)
# Strong finite Galerkin layer recovery from coherent prefix operators; no Born approximation.
d=9; layers=4; tau=.07; Lambda=30.; ks=np.array([(i,j) for i in range(-1,2) for j in range(-1,2)]); H0=np.diag(3*np.sum(ks**2,axis=1)); diffk=ks[:,None,:]-ks[None,:,:]; shifts=[np.all(diffk==q,axis=2).astype(float) for q in [(1,0),(0,1),(1,1)]]; clean=[np.eye(d,dtype=complex)]; H=[]; noisy=[clean[0]]; noise_eps=2e-5
for j in range(layers):
 coeff=rng.normal(size=3)+1j*rng.normal(size=3); W=sum(z*S+z.conjugate()*S.T for z,S in zip(coeff,shifts)); W*=22/np.linalg.norm(W,2); A=H0+W; H.append(A); clean.append(expm(-1j*tau*A)@clean[-1]); E=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); E*=noise_eps/np.linalg.norm(E,'fro'); noisy.append(clean[-1]+E)
# unitary polar projection and eigenphase clipping; actual error checked against conservative 8eps/c0.
from scipy.linalg import polar, schur
rec=[]; rec0=[]; errors=[]; bounds=[]; c0=np.sin(tau*Lambda)/Lambda
for j in range(1,layers+1):
 def recover(S):
  U,_=polar(S); T,Z=schur(U,output='complex'); ev=np.clip(-np.angle(np.diag(T))/tau,-Lambda,Lambda);return (Z*ev)@Z.conj().T
 rec0.append(recover(clean[j]@clean[j-1].conj().T)); Uj,_=polar(noisy[j]); Ui,_=polar(noisy[j-1]); rec.append(recover(Uj@Ui.conj().T)); errors.append(np.linalg.norm(rec[-1]-H[j-1],'fro')); bounds.append(8*noise_eps/c0)
assert max(np.linalg.norm(a-b,'fro') for a,b in zip(rec0,H))<1e-11 and all(x<=y for x,y in zip(errors,bounds))
np.savez_compressed(D/'v4_strong_layers.npz',H=H,clean=clean,noisy=noisy,recovered=rec)
out['strong_inverse']={'dimension':d,'layers':layers,'tau':tau,'Lambda':Lambda,'max_eigenphase':max(tau*np.linalg.norm(x,2) for x in H),'max_potential_eigenphase':max(tau*np.linalg.norm(x-H0,2) for x in H),'known_kinetic_diagonal':np.diag(H0).tolist(),'inverse_lower':c0,'prefix_noise_Frobenius':noise_eps,'noiseless_max_error':max(np.linalg.norm(a-b,'fro') for a,b in zip(rec0,H)),'noisy_errors':errors,'conservative_bounds':bounds}
# Maxwell-exact polynomial magnetic field in dimensionless coordinates. Electron q=-e, positive Bz, CCW motion.
K=200e3*e; p=sqrt(K*(K+2*m_e*c*c))/c; speed=p*c*c/(K+m_e*c*c); radius=.05; B0=p/(e*radius); index=.36
# vector b=(-n*x*z,-n*y*z,1+n/2-n*(x*x+y*y)/2+n*z*z).
def bfield(x):
 x,y,z=x;return np.array([-index*x*z,-index*y*z,1+index/2-index*(x*x+y*y)/2+index*z*z])
# Independent variable azimuth phi; cylindrical velocity components (u_r,u_phi,u_z), momentum magnitude constant.
def rhs(phi,Y):
 r,z,ur,up,uz,t=Y; br=-index*r*z; bz=1+index/2-index*r*r/2+index*z*z; dt=r/up
 return dt*np.array([ur,uz,up*up/r-up*bz,-ur*up/r+ur*bz-uz*br,up*br,1.])
# reference r=1, speed normalized 1, scaled time R/v. Tune 4/5 and 3/5.
phis=2*np.pi*np.arange(6); samples=[]
for amp in (1e-5,1e-4,1e-3,1e-2):
 ini=np.array([1+amp,.7*amp,.4*amp,np.sqrt(1-(.4*amp)**2-(.2*amp)**2),-.2*amp,0.]); sol=solve_ivp(rhs,(0,phis[-1]),ini,t_eval=phis,rtol=2e-12,atol=2e-14,method='DOP853',max_step=.07); assert sol.success
 sol2=solve_ivp(rhs,(0,phis[-1]),ini,t_eval=phis,rtol=2e-13,atol=2e-15,method='DOP853',max_step=.035); assert sol2.success
 ret=np.linalg.norm(sol2.y[[0,1,2,4],-1]-ini[[0,1,2,4]]); cons=np.max(abs(np.sum(sol2.y[2:5]**2,axis=0)-1)); diff=np.max(abs(sol.y-sol2.y)); samples.append({'initial_scale':amp,'five_turn_phase_space_error':ret,'radial_vertical_position_error_m':float(radius*np.linalg.norm(sol2.y[:2,-1]-ini[:2])),'energy_invariant_error':float(cons),'solver_crosscheck':float(diff),'five_turn_time_ns':float(sol2.y[-1,-1]*radius/speed*1e9),'one_turn_position_error_m':float(radius*np.linalg.norm(sol2.y[:2,1]-ini[:2]))})
 assert cons<1e-10 and diff<1e-9
# Linear radial/vertical oscillator block for dimensionless position/slope.
def mat(nu,t):return np.array([[np.cos(nu*t),np.sin(nu*t)/nu],[-nu*np.sin(nu*t),np.cos(nu*t)]])
lin=max(np.linalg.norm(mat(nu,10*np.pi)-np.eye(2)) for nu in (.8,.6)); assert lin<1e-13
out['ring']={'K_keV':200,'radius_mm':radius*1e3,'B0_mT':B0*1e3,'gradient_T_per_m':-index*B0/radius,'tunes':[.8,.6],'five_turn_linear_error':lin,'nominal_five_turn_ns':10*np.pi*radius/speed*1e9,'tracking':samples}
fig,ax=plt.subplots(1,2,figsize=(7.1,3.4));t=np.linspace(0,2*np.pi,500);a=.15;ax[0].plot(np.cos(t),np.sin(t),lw=2,label='Reference orbit');ax[0].plot((1+a)*np.cos(t),(1+a)*np.sin(t),'--',color='.5');ax[0].plot((1-a)*np.cos(t),(1-a)*np.sin(t),'--',color='.5');ax[0].plot(1,0,'ro',label='Reference crossing');ax[0].set(aspect='equal',xlabel='x/R',ylabel='y/R');ax[0].legend(fontsize=7)
ax[1].loglog([s['initial_scale'] for s in samples],[s['radial_vertical_position_error_m']*1e9 for s in samples],'o-');ax[1].set(xlabel='Initial normalized deviation',ylabel='5-turn position residual (nm)');ax[1].grid(alpha=.3);fig.tight_layout();fig.savefig(G/'v4_ring.pdf');plt.close(fig)
# Analytic current shell boundary realization, l=1 and l=3 harmonic potential.
from scipy.constants import mu_0
from numpy.polynomial.legendre import legval,legder
shell=.075; A1=B0*(1+index/2); A3=B0*index/(3*radius**2); theta=np.linspace(0,np.pi,2001); x=np.cos(theta); amps={1:A1,3:A3}; J=np.zeros_like(theta); normerr=0.; Efield=0.
for l,Al in amps.items():
 pol=np.zeros(l+1);pol[-1]=1; P=legval(x,pol); dP=legval(x,legder(pol)); Aout=-l/(l+1)*Al*shell**(2*l+1)
 inn=l*Al*shell**(l-1)*P; ext=-(l+1)*Aout*shell**(-l-2)*P; normerr=max(normerr,float(np.max(abs(inn-ext)))); J+=(2*l+1)/(l+1)*Al*shell**(l-1)*np.sin(theta)*dP/mu_0
 Efield+=2*np.pi/mu_0*l/(l+1)*Al**2*shell**(2*l+1)
assert normerr<1e-15
out['ring']['source_shell']={'radius_mm':shell*1e3,'A1_T':A1,'A3_T_per_m2':A3,'peak_abs_surface_current_A_per_m':float(max(abs(J))),'normal_B_boundary_residual_T':normerr,'total_magnetic_energy_J':Efield}
fig,ax=plt.subplots(1,2,figsize=(7.0,3.6)); t=np.linspace(0,2*np.pi,500); ax[0].plot(shell*1e3*np.cos(t),shell*1e3*np.sin(t),label='Continuous current shell'); ax[0].plot([-radius*1e3,radius*1e3],[0,0],'o',label='Reference orbit (section)'); ax[0].set(xlabel='Transverse diameter coordinate (mm)',ylabel='Vertical coordinate (mm)',aspect='equal');ax[0].legend(fontsize=7,loc='upper center'); ax[1].plot(theta*180/np.pi,J/1000); ax[1].set(xlabel='Polar angle (deg)',ylabel='Azimuthal sheet current (kA/m)');ax[1].grid(alpha=.3);fig.tight_layout();fig.savefig(G/'v4_source_shell.pdf');plt.close(fig)
# Exact relativistic two-body moving-target kinematics (energies in eV, c=1).
a=physical_constants['electron mass energy equivalent in MeV'][0]*1e6; amu=physical_constants['atomic mass constant energy equivalent in MeV'][0]*1e6
recoil=[]
for species,A in [('C',12),('O',16),('Si',28)]:
 for K_eV in (60e3,80e3,200e3):
  mass=A*amu; E=a+K_eV; p0=sqrt(K_eV*(K_eV+2*a)); stat=2*mass*K_eV*(K_eV+2*a)/((mass+a)**2+2*mass*K_eV)
  # stable conservative upper bound for gain with |Q|<=q at T=300K modeled Gaussian.
  sigma=sqrt(mass*8.617333262e-5*300); q=6*sigma; kin=q*q/(np.hypot(mass,q)+mass); pf=sqrt((K_eV+kin)*(K_eV+kin+2*a)); transfer=q+p0+pf; ub=transfer**2/(np.hypot(mass,transfer)+mass)
  recoil.append({'species':species,'K_keV':K_eV/1000,'stationary_exact_eV':stat,'assumed_T_K':300,'momentum_cutoff_sigma':6,'conservative_gain_bound_eV':ub,'gaussian_target_tail':chi.sf(6,df=3)})
out['recoil']=recoil
# Exact zero-event confidence and simple discrimination planning (not executed physical trials).
alpha=.05/3; limit=1e-5; n0=ceil(log(alpha)/np.log1p(-limit)); gap=.10; ntest=ceil(2*log(1/alpha)/gap**2)
out['statistical_design']={'family_alpha':.05,'per_family_alpha':alpha,'zero_event_rate_limit':limit,'zero_event_trials_required':n0,'zero_event_upper_at_n':-np.expm1(log(alpha)/n0),'assumed_certified_probability_gap':gap,'independent_test_electrons_required':ntest}
(D/'verification_v4.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
