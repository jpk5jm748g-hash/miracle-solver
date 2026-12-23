"""V6: exact rational two-use witness/certificate and synthetic tilt, optics, damage checks."""
from pathlib import Path
from fractions import Fraction as F
import math,json,sys,platform,itertools
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]; data=root/'data'; figs=root/'figures'
rng=np.random.default_rng(20261201); out={}
# Two-use adaptive model: exhaustive coarse grid followed by local grids, not proof of optimality.
eta=.95;q=1-eta;mu=1.
def sample(p,l,f):
    A=1-p; B=eta*p; s=A+B; t=q*p*l; v=f*np.minimum(s,np.maximum(0,mu-p-t))
    r=np.sqrt(np.maximum(0,A*B*v*(s-v)))/s
    center=B*v/s; w=np.clip(v*(B/s+eta/q),center-r,center+r)
    with np.errstate(invalid='ignore',divide='ignore'):
        g=B+eta*(v+2*w)-(B-q*w+eta*v)**2/(s-q*v)-np.divide(q*w*w,v,out=np.zeros_like(v),where=v>0)+eta*t-np.divide(eta**2*t*t,q*p-q*t,out=np.zeros_like(t),where=(q*p-q*t)>0)
    return g,v,w,t
bounds=[(.00001,.99999),(0.,1.),(0.,1.)]
for n in [81,51,51,51,51]:
    P,L,G=np.meshgrid(*[np.linspace(a,b,n) for a,b in bounds],indexing='ij');g,v,w,t=sample(P,L,G)
    idx=np.unravel_index(np.argmax(g),g.shape); x=np.array([P[idx],L[idx],G[idx]]);steps=np.array([(b-a)/(n-1) for a,b in bounds]); bounds=[(max(0,a-2*b),min(1,a+2*b)) for a,b in zip(x,steps)]
    del P,L,G,g,v,w,t
p,l,f=x;g,v,w,t=sample(np.array(p),np.array(l),np.array(f)); A=1-p;B=eta*p;s=A+B
u=np.array([np.sqrt(A),np.sqrt(B)])/np.sqrt(s); z=np.array([-np.sqrt(B),np.sqrt(A)])/np.sqrt(s)
vecp=np.sqrt(v/s)*u+np.sqrt(1-v/s)*z; vecm=np.sqrt(v/s)*u-np.sqrt(1-v/s)*z
r=np.sqrt(A*B*v*(s-v))/s; mix=(w-B*v/s+r)/(2*r) if r>0 else .5
Q=mix*np.outer(vecp,vecp)+(1-mix)*np.outer(vecm,vecm); D=np.diag([A,B]); M=np.sqrt(D)@Q@np.sqrt(D)
# Construct an interior feasible rational point, maintaining budget by shrinking M and t.
M=(1-1e-7)*M+1e-8*D; t*=1-1e-7
R=lambda x:F(float(x)).limit_denominator(10**11)
p=R(p); t=R(t); a,b,d=map(R,[M[0,0],M[0,1],M[1,1]]); ee=F(19,20);qq=1-ee;mm=F(1);A=1-p;B=ee*p;s=A+B
v=a+2*b+d;w=b+d
# fraction exact PSD test for real symmetric 2x2 matrix
psd=lambda a,b,d:a>=0 and d>=0 and a*d>=b*b
assert psd(a,b,d) and psd(A-a,-b,B-d) and 0<=t<=qq*p and p+v+t<=mm
# concave g and gradient at witness (quotients of affine functions).
h=B-qq*w+ee*v; den=s-qq*v; den2=qq*p-qq*t
val=B+ee*(v+2*w)-h*h/den-qq*w*w/v+ee*t-ee*ee*t*t/den2
# derivative wrt p,v,w,t, with s=1-qp
GP=ee-2*h*ee/den-h*h*qq/den**2+ee*ee*t*t*qq/den2**2
GV=ee-2*h*ee/den-h*h*qq/den**2+qq*w*w/v**2
GW=2*ee+2*h*qq/den-2*qq*w/v
GT=ee-2*ee*ee*t/den2-ee*ee*t*t*qq/den2**2
const=val-GP*p-GV*v-GW*w-GT*t
# tangent upper: PSD dual of M box; search multiplier without external solver, then certify with fractions.
# For chosen lambda, Y = D^-1/2 (D^1/2 H D^1/2)_+ D^-1/2 is feasible in exact arithmetic.
Dflt=np.diag([float(A),float(B)]); S=np.sqrt(Dflt); inv=np.diag(1/np.diag(S))
best=None
for lf in np.linspace(max(0,float(GT)-.2),max(0,float(GT))+.2,3001):
    lam=R(lf); H=np.array([[float(GV-lam),float(GV-lam+GW/2)],[float(GV-lam+GW/2),float(GV-lam+GW)]])
    ev,U=np.linalg.eigh(S@H@S); Y=inv@(U@np.diag(np.maximum(0,ev))@U.T)@inv
    y0,y1,y2=map(R,[Y[0,0]+1e-9,Y[0,1],Y[1,1]+1e-9]); h0=GV-lam;h1=h0+GW/2;h2=h0+GW
    if not (psd(y0,y1,y2) and psd(y0-h0,y1-h1,y2-h2)):continue
    ub=const+lam*mm+max(y0,GP-lam+ee*y2+qq*max(F(0),GT-lam))
    if best is None or ub<best[0]:best=(ub,lam,y0,y1,y2)
assert best is not None; ub,lam,y0,y1,y2=best; assert ub>=val
out['adaptive_two_use']={'eta':'19/20','budget':1,'lower':float(4*val),'upper':float(4*ub),'gap':float(4*(ub-val)),'p':float(p),'v':float(v),'w':float(w),'t':float(t),'lambda':float(lam),'fractions':{k:str(x) for k,x in dict(p=p,t=t,a=a,b=b,d=d,lam=lam,y0=y0,y1=y1,y2=y2,lower=4*val,upper=4*ub).items()}}
# Exact strong-screen tilt path Fourier inversion. M=3, L=4, integer gaps 1,3,9 give distinct balanced-ternary labels.
m=3;layers=4; k=np.arange(-1,2);gaps=m**np.arange(layers-1); npaths=m**(layers-1);angles=2*np.pi*np.arange(npaths)/npaths
Fmat=np.exp(-2j*np.pi*k[:,None]*np.arange(m)[None,:]/m)/np.sqrt(m)
ph=rng.uniform(-2.9,2.9,(layers,m)); masks=np.exp(1j*ph); Ds=np.array([Fmat@np.diag(row)@Fmat.conj().T for row in masks])
base=.37; paths=list(itertools.product(range(m),repeat=layers-1)); freq=np.array([sum(gaps*k[list(path)]) for path in paths]); assert len(set(freq))==npaths
V=np.exp(-1j*angles[:,None]*freq); phases=np.exp(-1j*base*np.outer(gaps,k*k))
exits=[]
for t0 in angles:
    U=Ds[0].copy()
    for j in range(layers-1):U=Ds[j+1]@np.diag(phases[j]*np.exp(-1j*t0*gaps[j]*k))@U
    exits.append(U)
exits=np.array(exits); nois=rng.normal(size=exits.shape)+1j*rng.normal(size=exits.shape);nois*=1e-5/np.linalg.norm(nois)
# Reconstruct all screens via row Gram of path tensors, peeling known first screen and its propagation at each step.
def peel(Us):
    rec=[]; U=Us.copy()
    for j in range(layers-1):
        pp=list(itertools.product(range(m),repeat=layers-1-j));ff=np.array([sum(gaps[j:]*k[list(path)]) for path in pp]); W=np.exp(-1j*angles[:,None]*ff)
        coeff=np.einsum('tp,tba->pba',W.conj(),U)/len(angles)
        # fix first hidden mode 0, sum Gram over output and all suffix paths
        c0=coeff[np.array([path[0]==0 for path in pp])].reshape(-1,m)
        ev,X=np.linalg.eigh(c0.conj().T@c0); row=X[:,-1].conj(); idx=np.argmax(abs(row));row*=np.exp(-1j*np.angle(row[idx]));
        # circulate by simultaneous shifts of row and column indices
        D0=np.array([np.roll(row,jj) for jj in range(m)])
        # exact model row corresponds to a unitary circulant; project onto that class
        z0=np.diag(Fmat.conj().T@D0@Fmat).copy(); z0/=abs(z0);D0=Fmat@np.diag(z0)@Fmat.conj().T
        rec.append(z0)
        for ii,t0 in enumerate(angles):U[ii]=U[ii]@D0.conj().T@np.diag(np.conj(phases[j]*np.exp(-1j*t0*gaps[j]*k)))
    z0=np.diag(Fmat.conj().T@U.mean(axis=0)@Fmat).copy();z0/=abs(z0);rec.append(z0)
    return np.array(rec)
# numpy diag may be read-only; copy in function below is used for last, first separately handled.
rec=peel(exits);recn=peel(exits+nois)
def err(z):
    return max(np.linalg.norm(r*np.exp(-1j*np.angle(np.vdot(t,r)))-t) for r,t in zip(z,masks))
assert err(rec)<1e-12 and err(recn)<1e-3
# Independently evaluate the conservative stability recursion derived in the manuscript.
delta=float(np.linalg.norm(nois)); stability=[]
for j in range(layers-1):
    ep=delta/np.sqrt(len(angles)); zz=2*ep+ep**2; assert zz<.5
    er=2*np.sqrt(2*m)*zz/(1-zz); stability.append(er);delta+=np.sqrt(len(angles))*er
stability.append(2*delta/np.sqrt(len(angles)))
for j,(r0,t0) in enumerate(zip(recn,masks)):
    assert np.linalg.norm(r0*np.exp(-1j*np.angle(np.vdot(t0,r0)))-t0)<=stability[j]
out['tilt_inverse']={'stability_screen_l2_bounds':stability,'layers':layers,'modes':m,'gaps':gaps.tolist(),'distinct_paths':npaths,'tilts':len(angles),'sampling_orthogonality_error':float(np.linalg.norm(V.conj().T@V/npaths-np.eye(npaths),2)),'max_gauge_adjusted_screen_l2_error':float(err(rec)),'noisy_error':float(err(recn)),'exit_noise_frobenius':float(np.linalg.norm(nois)),'dimensionless_tilt_span':float(angles[-1])}
np.savez_compressed(data/'v6_tilt_inverse.npz',masks=masks,gaps=gaps,tilt=angles,exit=exits,exit_noisy=exits+nois,recovered=rec,recovered_noisy=recn)
# Exact Dirac Landau spectral curvature bound in uniform B (positive energies, fixed p_z).
from scipy.constants import electron_mass as mass, elementary_charge as e, c,hbar,mu_0
Enom=(mass*c*c+200e3*e);Bfield=.03298067; n0=round((Enom**2-(mass*c*c)**2)/(2*hbar*e*Bfield*c*c)); E=np.sqrt((mass*c*c)**2+2*n0*hbar*e*Bfield*c*c); epsilon=hbar*e*Bfield*c*c/E**2; T=2*np.pi*E/(e*Bfield*c*c)
Ns=np.array([100,1000,10000,100000]); bound=np.pi*epsilon*Ns**2/(1-2*Ns*epsilon)**1.5
# stable phase remainder of sqrt(1+x)-1-x/2 = -x^2/[2(1+sqrt(1+x))^2]
x=2*epsilon*Ns; residual=2*np.pi/epsilon*x*x/(2*(1+np.sqrt(1+x))**2); assert np.all(residual<=bound)
Nlim=math.floor(np.sqrt(.001/(np.pi*epsilon))); Nlim-=int(np.pi*epsilon*Nlim**2/(1-2*Nlim*epsilon)**1.5>.001); R_shell=.55; R_init=.06; assert R_init+c*T<R_shell; shell_current=1.5*Bfield/mu_0; shell_energy=np.pi*Bfield**2*R_shell**3/mu_0
out['landau']={'B_T':Bfield,'reference_index':n0,'source_shell_radius_m':R_shell,'initial_support_radius_m':R_init,'causal_radius_m':R_init+c*T,'ideal_shell_max_surface_current_A_per_m':shell_current,'ideal_shell_total_field_energy_J':shell_energy,'certified_integer_halfwidth_1mrad_model':Nlim,'reference_energy_keV':E/e/1000,'epsilon':epsilon,'period_ns':T*1e9,'mode_half_width':Ns.tolist(),'phase_bound_rad':bound.tolist(),'positive_offset_phase_rad':residual.tolist(),'max_halfwidth_for_1mrad_approx':float(np.sqrt(.001/(np.pi*epsilon)))}
# Same energy-loss outcome, different irreversible branches: energy and momentum degenerate labels.
prob=.3; theta=np.arcsin(np.sqrt(prob)); U=np.array([[np.cos(theta),-np.sin(theta),0],[np.sin(theta),np.cos(theta),0],[0,0,1]])
S=np.array([[1,0,0],[0,0,1],[0,1,0]]); state=U[:,0];alt=S@state
assert np.allclose([abs(state[0])**2,sum(abs(state[1:])**2)],[abs(alt[0])**2,sum(abs(alt[1:])**2)])
out['damage_nonidentifiability']={'shared_loss_probability':prob,'damage_model_A':float(abs(state[2])**2),'damage_model_B':float(abs(alt[2])**2),'unitarity_residual':float(np.linalg.norm(U.T@U-np.eye(3)))}
# Anytime conditional concentration for nonstationary simulated damage.
n=20000; probs=.02+.15*np.arange(n)/n; y=rng.binomial(1,probs);ns=np.arange(1,n+1);rad=np.sqrt(np.log(2*np.pi**2*ns**2/(6*.05))/(2*ns)); observed=np.cumsum(y)/ns;true=np.cumsum(probs)/ns
assert np.all(abs(observed-true)<=rad)
out['anytime_damage']={'synthetic':True,'n':n,'observed':float(observed[-1]),'predictable_mean':float(true[-1]),'radius':float(rad[-1]),'all_prefixes_covered':True}
# Graphics
fig,ax=plt.subplots(1,2,figsize=(7.1,3.1));ax[0].semilogy(Ns,bound,'o-');ax[0].axhline(.001,ls='--',color='.4');ax[0].set(xlabel='Landau band half-width',ylabel='One-turn phase error bound (rad)');ax[0].grid(alpha=.2)
ax[1].plot(ns,observed,label='Observed damage rate');ax[1].plot(ns,true,label='Predictable mean');ax[1].fill_between(ns,np.maximum(0,observed-rad),np.minimum(1,observed+rad),alpha=.2,label='Anytime interval');ax[1].set(xlabel='Exposures',ylabel='Damage probability',ylim=(0,.3));ax[1].legend(fontsize=7,frameon=False);fig.tight_layout();fig.savefig(figs/'v6_optics_validation.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.6,3.1));ax.plot(np.arange(npaths),np.sort(freq),'o',ms=3);ax.set(xlabel='Sorted scattering path',ylabel='Tilt spectral index',title='Four-screen coherent path separation');ax.grid(alpha=.2);fig.tight_layout();fig.savefig(figs/'v6_tilt_paths.pdf');plt.close(fig)
# Dimensioned ideal uniform-field shell, equatorial cross-section (not a winding design).
from matplotlib.patches import Circle, FancyArrowPatch
fig,ax=plt.subplots(figsize=(6.6,4.0));ax.set_aspect('equal');ax.axis('off');ax.set_xlim(-.73,1.2);ax.set_ylim(-.64,.64)
ax.add_patch(Circle((0,0),R_shell,fill=False,ec='#24475d',lw=2.0));ax.add_patch(Circle((0,0),R_init,fill=False,ec='#6f8996',ls='--',lw=1.1));ax.add_patch(Circle((0,0),.05,fill=False,ec='#aa4b29',lw=1.5));
ax.annotate('Ideal current sheet\n$R=550$ mm',xy=(-.38,.40),xytext=(-.68,.58),fontsize=9,arrowprops=dict(arrowstyle='-',color='.35'));ax.annotate('Initial support radius\n$R_0=60$ mm',xy=(.045,.04),xytext=(.65,.31),fontsize=9,arrowprops=dict(arrowstyle='-',color='.35'));ax.annotate('Reference orbit\n$r=50$ mm',xy=(.043,-.025),xytext=(.65,.04),fontsize=9,arrowprops=dict(arrowstyle='-',color='.35'));ax.text(.65,-.19,'$B_0=32.98067$ mT\nnormal to section',fontsize=9);ax.add_patch(Circle((-.27,-.22),.022,fill=False,ec='#24475d'));ax.plot(-.27,-.22,'.',c='#24475d');ax.text(-.34,-.29,'$B_z$',fontsize=8);ax.annotate('',xy=(R_shell,0),xytext=(0,0),arrowprops=dict(arrowstyle='<->',lw=.8,color='.45'));ax.text(.25,-.06,'550 mm',fontsize=8);ax.text(-.52,-.61,'Equatorial section; source sheet and free orbit only',fontsize=8);fig.tight_layout();fig.savefig(figs/'v6_uniform_shell.pdf');plt.close(fig)
out['environment']={'python':sys.version.split()[0],'numpy':np.__version__,'platform':platform.platform(),'seed':20261201,'external_solver':False}
(data/'verification_v6.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
