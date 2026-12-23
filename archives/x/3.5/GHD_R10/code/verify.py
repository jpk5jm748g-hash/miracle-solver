#!/usr/bin/env python3
"""Deterministic benchmarks; none of the kinetic rates are fitted to the quantum model."""
from pathlib import Path
import json, itertools, platform
import numpy as np
import scipy
from scipy.optimize import root
from scipy.linalg import null_space, eigh, eigvals
from scipy.integrate import solve_ivp
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; O=R/'results'; F=R/'figures'; O.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'figure.dpi':150,'axes.spines.top':False,'axes.spines.right':False})
J={'environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sp.__version__},'units':'hbar=2m=1 for Lieb-Liniger; separate dimensionless lattice and kinetic benchmarks'}
# finite-volume Bethe roots, unique by strict convexity
N=6; L=12.; c=1.5; I=np.arange(N)-(N-1)/2
fun=lambda k:L*k+np.sum(2*np.arctan((k[:,None]-k[None,:])/c),axis=1)-2*np.pi*I
sol=root(fun,2*np.pi*I/L,tol=1e-12); k=sol.x; res=np.max(np.abs(fun(k)))
J['bethe']={'N':N,'L':L,'c':c,'roots':k.tolist(),'max_residual':float(res),'root_error_bound_2norm':float(np.linalg.norm(fun(k))/L),'energy':float(k@k)}
assert res<1e-10
# TBA and dressing on midpoint quadratures; compare resolutions and cutoffs
rows=[]; curves=None
for B,n in [(6,120),(8,160),(8,320),(10,400),(12,480)]:
 d=2*B/n; x=-B+d*(np.arange(n)+.5); T=d/(2*np.pi)*2*c/(c*c+(x[:,None]-x[None,:])**2)
 w=((x-.4)**2-1.)/1.5; eps=w.copy()
 for it in range(5000):
  e=w-T@np.logaddexp(0,-eps)
  if np.max(abs(e-eps))<2e-13: eps=e; break
  eps=e
 occ=1/(1+np.exp(eps)); A=np.eye(n)-T*occ[None,:]
 h=np.column_stack([np.ones(n),2*x,x*x]); hd=np.linalg.solve(A,h); rs=hd[:,0]/(2*np.pi); rp=occ*rs; ve=hd[:,1]/hd[:,0]
 # quadrature L = (1/2) integral rho_p f rho_p' f' |v-v'| (Tdr)^2 (h^dr/rho_s - h'^dr/rho_s')^2
 Td=np.linalg.solve(A,T/d); H=np.column_stack([np.ones(n),x,x*x]); Hdr=np.linalg.solve(A,H)
 g=Hdr/rs[:,None]; diff=g[:,None,:]-g[None,:,:]; weight=.5*d*d*(rp*(1-occ))[:,None]*(rp*(1-occ))[None,:]*abs(ve[:,None]-ve[None,:])*Td**2
 Ons=np.einsum('ij,ija,ijb->ab',weight,diff,diff); C=d*(Hdr.T*(rp*(1-occ)))@Hdr
 tr=float(np.max(abs(eps-w+T@np.logaddexp(0,-eps)))); dr=float(np.max(abs(A@hd-h)))
 q=float(np.max(T@occ)); current=float(d*np.sum(rp*(ve-2*x)))
 row={'cutoff':B,'nodes':n,'tba_residual':tr,'tba_global_contraction_factor':float(np.max(T.sum(axis=1))),'dressing_residual':dr,'contraction_factor_dressing':q,'density':float(d*rp.sum()),'energy_density':float(d*(rp*x*x).sum()),'particle_current_identity_residual':abs(current),'onsager_min_eigenvalue':float(np.linalg.eigvalsh(Ons)[0]),'onsager':Ons.tolist(),'susceptibility':C.tolist()}; rows.append(row)
 assert tr<1e-10 and dr<1e-9 and q<1 and abs(current)<1e-10 and np.linalg.eigvalsh(Ons)[0]>-1e-10
 curves=x,rp,ve
J['tba']=rows
fig,ax=plt.subplots(figsize=(6.2,3.0)); x,rp,ve=curves; ax.plot(x,rp,label='Root density'); ax.set(xlim=(-4,4),xlabel='Rapidity',ylabel='Root density'); bx=ax.twinx(); bx.spines['right'].set_visible(True); bx.plot(x,ve,'--',color='tab:orange',label='Effective velocity'); bx.plot(x,2*x,':',color='gray',label='Bare velocity'); bx.set_ylabel('Velocity'); ax.legend(loc='upper left'); bx.legend(loc='lower right'); fig.tight_layout(); fig.savefig(F/'tba.pdf'); plt.close(fig)
# linearized Euler-scale GHD density response of a Gaussian packet, quadrature
xx=np.linspace(-30,50,401); times=[0,2,5,10]; width=2.; densweight=d*rp*(1-occ)*Hdr[:,0]**2
fig,ax=plt.subplots(figsize=(6.2,3.0)); profiles=[]
for tt in times:
 profile=np.exp(-.5*((xx[:,None]-ve[None,:]*tt)/width)**2)@densweight/(np.sqrt(2*np.pi)*width)
 profiles.append(profile); ax.plot(xx,profile,label=f't={tt}')
ax.set(xlabel='Position',ylabel='Linearized density response'); ax.legend(); fig.tight_layout(); fig.savefig(F/'ballistic.pdf'); plt.close(fig)
np.savetxt(O/'ghd_ballistic.csv',np.column_stack([xx,*profiles]),delimiter=',',header='x,'+','.join('t_'+str(t) for t in times),comments='')
J['ghd_ballistic']={'width':width,'times':times,'exact_quadrature_total_weight':float(densweight.sum()),'spatial_window_integrals':[float(np.trapezoid(p,xx)) for p in profiles]}
# free-lattice microscopic Euler limit, exact phase bound
qv=np.array([.2,.1,.05,.025]); kk=np.linspace(-np.pi,np.pi,512); exact_errors=[]
for q0 in qv:
 tt=1/q0; err=np.max(abs(np.exp(-1j*tt*(-2*np.cos(kk+q0/2)+2*np.cos(kk-q0/2)))-np.exp(-1j*tt*q0*2*np.sin(kk))))
 assert err<=tt*q0**3/12+1e-12; exact_errors.append(float(err))
J['free_euler']={'q':qv.tolist(),'phase_errors':exact_errors,'time':'1/q','bound':'q^2/12'}
# finite classical reversible collision graph; translations of one triple and one quadruple
M=5; v=np.arange(-M,M+1); n=len(v); aa=[];bb=[]
for j in range(-M+2,M-1):
 aa.append([j-2,j+1,j+1]); bb.append([j-1,j-1,j+2])
aa.append([-2,0,0,0]);bb.append([-1,-1,-1,1]);
counts=lambda seq: np.array([np.bincount(np.array(a)+M,minlength=n) for a in seq]).T
A=counts(aa); B=counts(bb); S=B-A; inv=np.array([v**0,v,v*v]); rank=sp.Matrix(S.tolist()).rank(); assert rank==n-3 and np.all(inv@S==0)
fstar=np.exp(-.09*v*v); rates=np.exp(A.T@np.log(fstar)); assert np.max(abs(rates-np.exp(B.T@np.log(fstar))))<1e-13
D=np.diag(fstar); Di=np.diag(1/np.sqrt(fstar)); C=Di@S@np.diag(rates)@S.T@Di; evals,U=eigh(C); gap=evals[3]; sig=np.linalg.svd(S,compute_uv=False)[-1]; assert gap>0
# initial data satisfying all constraints and explicit entropy sublevel
f0=fstar+.015*S[:,3]; H=lambda f: np.sum(f*np.log(f/fstar)-f+fstar)
H0=H(f0); cap=fstar.min()*(1-np.log(2))/2; assert H0<cap
m=fstar.min()/2; upper=2*fstar.max(); gamma=2*(rates.min()/16)*sig**2*(m/upper)**2/upper
rhs=lambda t,f:S@(np.exp(A.T@np.log(f))-np.exp(B.T@np.log(f)))
t=np.linspace(0,40,401); sol=solve_ivp(rhs,(0,t[-1]),f0,t_eval=t,rtol=2e-11,atol=2e-13,method='DOP853'); assert sol.success
hs=np.array([H(f) for f in sol.y.T]); cons=np.max(abs(inv@(sol.y-fstar[:,None]))); assert cons<1e-10 and hs[-1]<H0 and np.max(np.diff(hs))<1e-11 and np.min(sol.y)>0
np.savetxt(O/'collision_history.csv',np.column_stack([t,hs,sol.y.T]),delimiter=',',header='time,relative_entropy,'+','.join('f_'+str(i) for i in v),comments='')
np.savetxt(O/'stoichiometry.csv',S,delimiter=',',fmt='%d');
J['collision']={'velocities':v.tolist(),'channels':len(aa),'exact_rank':rank,'nullity':n-rank,'linear_gap':float(gap),'sigma_min':float(sig),'integer_gram_trace':int(np.trace(S.T@S)),'integer_gram_determinant':int(sp.Matrix((S.T@S).tolist()).det()),'analytic_sigma_squared_lower':float(1/int(np.trace(S.T@S))**(rank-1)),'entropy_bound_rate':float(gamma),'initial_entropy':float(H0),'final_entropy':float(hs[-1]),'max_conservation_error':float(cons),'minimum_population':float(sol.y.min()),'entropy_sublevel_cap':float(cap)}
fig,ax=plt.subplots(figsize=(6.2,3.0)); ax.semilogy(t,np.maximum(hs,1e-17),label='Numerical entropy'); ax.semilogy(t,H0*np.exp(-gamma*t),'--',label='Proved bound (parameters evaluated numerically)'); ax.set(xlabel='Kinetic time',ylabel='Relative entropy'); ax.legend(); fig.tight_layout(); fig.savefig(F/'entropy.pdf'); plt.close(fig)
# linearized hydrodynamics: equilibrium-normalized collision + streaming
P=U[:,:3]; Q=U[:,3:]; Vel=np.diag(v); Euler=P.T@Vel@P; Diff=P.T@Vel@Q@np.diag(1/evals[3:])@Q.T@Vel@P
speeds, W=eigh(Euler); att=np.diag(W.T@Diff@W); assert np.min(np.linalg.eigvalsh(Diff))>-1e-10
ks=gap/np.max(abs(v))*np.array([.2,.1,.05,.025,.0125]); errs=[]
for kappa in ks:
 ex=eigvals(-C-1j*kappa*Vel); slow=ex[np.argsort(abs(ex))[:3]]; slow=slow[np.argsort(-slow.imag)]; pred=-1j*kappa*speeds-kappa*kappa*att; errs.append(float(np.max(abs(slow-pred))))
J['hydro']={'euler_speeds':speeds.tolist(),'attenuations':att.tolist(),'diffusion_eigenvalues':np.linalg.eigvalsh(Diff).tolist(),'wave_numbers':ks.tolist(),'max_mode_errors':errs,'last_error_ratio':errs[-2]/errs[-1]}
assert errs[-1]<errs[0] and errs[-2]/errs[-1]>6
fig,ax=plt.subplots(figsize=(6.2,3.0)); ax.loglog(ks,errs,'o-',label='Slow-mode error'); ax.loglog(ks,errs[-1]*(ks/ks[-1])**3,'--',label='Cubic scaling'); ax.set(xlabel='Wave number',ylabel='Absolute eigenvalue error'); ax.legend(); fig.tight_layout(); fig.savefig(F/'hydro.pdf'); plt.close(fig)
# microscopic finite lattice unitary benchmark, exact diagonalization in fixed N sector
L=8; N=4; basis=[sum(1<<j for j in a) for a in itertools.combinations(range(L),N)]; idx={s:i for i,s in enumerate(basis)}; dim=len(basis)
def hop(d):
 out=np.zeros((dim,dim))
 for l,s in enumerate(basis):
  for j in range(L):
   k=(j+d)%L
   if not (s>>j&1) or s>>k&1: continue
   u=s^(1<<j); sign=(-1)**((s&((1<<j)-1)).bit_count()+(u&((1<<k)-1)).bit_count()); out[idx[u|(1<<k)],l]+=sign
 return out+out.T
H0=-hop(1); charge=hop(2); V=np.diag([sum((s>>j&1)*(s>>((j+2)%L)&1)+.7*(s>>j&1)*(s>>((j+1)%L)&1) for j in range(L)) for s in basis]); comm=lambda a,b:a@b-b@a
assert np.max(abs(comm(H0,charge)))<1e-12
T=np.linspace(0,30,601); edrows=[]; fig,ax=plt.subplots(figsize=(6.2,3.0))
for lam in [0.,.1,.2,.4]:
 HH=H0+lam*V; E,U=eigh(HH); Z=U.T@charge@U; weights=abs(Z)**2/np.sum(abs(Z)**2); de=E[:,None]-E[None,:]; corr=np.array([np.sum(weights*np.cos(de*tt)) for tt in T]); curvature=np.sum(weights*de**2); commcur=np.linalg.norm(comm(HH,charge),'fro')**2/np.linalg.norm(charge,'fro')**2; assert abs(curvature-commcur)<1e-10
 # Abel-regularized exact projected memory, Khat(z)=1/Chat(z)-z
 z=.2; chat=np.sum(weights*z/(z*z+de*de)); khat=1/chat-z
 edrows.append({'lambda':lam,'curvature':float(curvature),'commutator_curvature':float(commcur),'correlation_t30':float(corr[-1]),'abel_memory_z_0.2':float(khat),'max_unitary_spectral_weight_error':float(abs(weights.sum()-1))}); ax.plot(T,corr,label=f'lambda={lam:g}')
 np.savetxt(O/f'unitary_lambda_{lam:g}.csv',np.column_stack([T,corr]),delimiter=',',header='time,correlation',comments='')
assert edrows[-1]['curvature']>0 and abs(edrows[-1]['curvature']/edrows[1]['curvature']-16)<1e-9
J['unitary']={'sites':L,'particles':N,'dimension':dim,'runs':edrows}; ax.set(xlabel='Microscopic time',ylabel='Normalized charge autocorrelation'); ax.legend(ncol=2); fig.tight_layout(); fig.savefig(F/'unitary.pdf'); plt.close(fig)
# Four-geometry identities: periodic Gaussian normalization, independent phase modes,
# and exact subset decomposition of microscopic short-time curvature.
length=12.; sig=.45; grid=length*np.arange(2048)/2048
periodic_g=sum(np.exp(-.5*((grid+a*length)/sig)**2) for a in range(-3,4))/(np.sqrt(2*np.pi)*sig)
gnorm=length/len(grid)*periodic_g.sum(); assert abs(gnorm-1)<1e-13
phase=2*np.pi*np.arange(16)/16; ph1,ph2,ph3=np.meshgrid(phase,phase,phase,indexing='ij'); phases=[ph1,ph2,ph3]; amp=np.array([.2,.3,.4]); x0=.37
source=sum(a*np.cos(2*np.pi*(j+1)*x0/length+p) for j,(a,p) in enumerate(zip(amp,phases)))
coeff=[np.mean(source*np.exp(-1j*p)) for p in phases]; expected=[a/2*np.exp(2j*np.pi*(j+1)*x0/length) for j,a in enumerate(amp)]; pherr=float(np.max(abs(np.array(coeff)-expected))); assert pherr<1e-14
Vparts=[np.diag([sum((s>>j&1)*(s>>((j+d)%L)&1) for j in range(L)) for s in basis])*a for d,a in [(1,.7),(2,1.)]]
curv=lambda X:np.linalg.norm(comm(X,charge),'fro')**2/np.linalg.norm(charge,'fro')**2
fsub=[0.,curv(Vparts[0]),curv(Vparts[1]),curv(Vparts[0]+Vparts[1])]; mob=fsub[3]-fsub[2]-fsub[1]+fsub[0]
cross=2*np.vdot(comm(Vparts[0],charge),comm(Vparts[1],charge)).real/np.linalg.norm(charge,'fro')**2; assert abs(mob-cross)<1e-12
J['geometry']={'periodic_gaussian_integral':float(gnorm),'T3_source_fourier_error':pherr,'mobius_curvature_values':fsub,'mobius_pair_increment':float(mob),'explicit_cross_term':float(cross),'scope':'ring and independent preparation phases; no full transverse trap dynamics'}
(O/'verification.json').write_text(json.dumps(J,indent=2)+'\n'); print(json.dumps({k:J[k] for k in ('bethe','collision','hydro','unitary')},indent=2)); print('ALL ASSERTIONS PASSED')
