"""R18 algebraic / finite-matrix cross-checks; not a proof by simulation.
Units t=a=e=hbar=1. Run from any directory, Python with NumPy/SciPy/Matplotlib.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh, expm
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp
from scipy.special import expit, gamma
ROOT=Path(__file__).resolve().parents[1]
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]],complex);sz=np.diag([1.,-1.]); I2=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
rng=np.random.default_rng(181124)
qmin=np.arccos(2-np.sqrt(23/22)); qmax=np.arccos(2-np.sqrt(2));vstar=4*np.sin(qmin)/(32/7)**3.5
C0=5**7*max(44,2/(np.pi*2*np.sin(np.arccos(2-np.sqrt(45/44)))))
def block(k,q,w):
 h=np.zeros((8,8),complex)
 for x in range(4):
  a=slice(2*x,2*x+2);b=slice(2*((x+1)%4),2*((x+1)%4)+2)
  h[a,a]=np.sin(k+np.pi*x/2)*sy+(np.cos(k+np.pi*x/2)+np.cos(q)-2)*sz
  h[a,b]=hops[0]*np.exp(1j*w*(x==3));h[b,a]=h[a,b].conj().T
 return h
def detpoly(s,k,w):
 c=np.cos(4*k);d=np.cos(w);return s*(s**3-2*s*(1+c)+2*(c-1))+(1-d)*(2*s*(s-1)+(1-c)/4)
def root(k,w):return np.arccos(2-np.sqrt(brentq(lambda s:detpoly(s,k,w),1,2+1e-10,xtol=1e-14)))
def projector(h):
 E,U=eigh(h);return (U*(E<0))@U.conj().T
# 1: clean crossing, root slope, trace and determinant tests.
slopes=[];derr=0.;trerr=0.;rerr=0.
for k in np.arange(32)*2*np.pi/32:
 for w in np.arange(32)*2*np.pi/32:
  q=root(k,w);h=block(k,q,w);E,U=eigh(h);v=U[:,4];sl=float(np.real(v.conj()@np.kron(np.eye(4),-np.sin(q)*sz)@v));slopes.append(sl)
  assert qmin-1e-12<=q<=qmax+1e-12 and sl>=vstar-1e-12
  rerr=max(rerr,abs(E[4]));trerr=max(trerr,abs(np.trace(h@h).real-8*((2-np.cos(q))**2+2)))
  qx=float(rng.uniform(-np.pi,np.pi));dnum=np.linalg.det(block(k,qx,w));derr=max(derr,abs(dnum-detpoly((2-np.cos(qx))**2,k,w)))
assert rerr<1e-11 and trerr<1e-10 and derr<1e-8
# 2: exact thermal kernel and geometric sums.
thermal=[]
for tau in [.03,.17,.8,2.0]:
 val=2*tau*quad(lambda x:expit(-x),0,np.inf,epsabs=1e-12)[0];exact=2*tau*np.log(2);assert abs(val-exact)<1e-10
 thermal.append(dict(tau=tau,integral=val,exact=exact))
geom=[]
for lam in [.1,.35,.6,.8]:
 n=np.arange(-250,251);a=np.sum(lam**abs(n));b=np.sum(n*n*lam**abs(n));direct=.5*a*a*b;exact=lam*(1+lam)**3/(1-lam)**5;assert abs(direct/exact-1)<1e-10;geom.append(dict(lam=lam,direct=direct,exact=exact))
# 3: original finite open Weyl model. Independently test deleted-site eigenvector identity,
# product inequalities, exact T=0 optical mass/position commutator, HS overlap bound,
# sharp-projection versus thermal Kubo comparison, and Duhamel at fixed finite time.
def model(sites,pot,flux,phi):
 ids={p:i for i,p in enumerate(sites)};n=2*len(sites);H=np.zeros((n,n),complex);K=H.copy();D=H.copy()
 for p,i in ids.items():
  a=slice(2*i,2*i+2);H[a,a]=-2*sz+pot[i]*I2
  for j in range(3):
   q=tuple(p[k]+(k==j) for k in range(3))
   if q not in ids:continue
   l=ids[q];b=slice(2*l,2*l+2);T=hops[j]*np.exp(1j*(flux*p[0]*(j==1)+phi*(j==2)))
   H[a,b]=T;H[b,a]=T.conj().T
   if j==2:K[a,b]=1j*T;K[b,a]=K[a,b].conj().T;D[a,b]=-T;D[b,a]=D[a,b].conj().T
 return H,K,D
sites=[(x,y,z) for x in range(3) for y in range(2) for z in range(3)];N=len(sites);Z=np.diag(np.repeat([p[2] for p in sites],2));rows=[]
def hs(A):return np.linalg.norm(A,'fro')/np.sqrt(N)
def kubo(E,U,K,D,f,eta):
 k=U.conj().T@K@U; d=U.conj().T@D@U; chi=np.sum((f[:,None]-f[None,:])*abs(k)**2/(1j*eta+E[:,None]-E[None,:]));return (np.dot(f,np.diag(d))+chi)/(N*eta)
for sigma,flux in [(.003,0.),(.2,np.pi/2),(120.,.71),(300.,np.pi/2)]:
 pot=sigma*rng.normal(size=N);H,K,D=model(sites,pot,flux,0);H0,_,_=model(sites,np.zeros(N),flux,0)
 E,U=eigh(H);E0,U0=eigh(H0);P=(U*(E<0))@U.conj().T;P0=(U0*(E0<0))@U0.conj().T
 pi=abs(U.reshape(N,2,-1))**2;pi=pi.sum(axis=1)
 u=3;v=13;keep=np.delete(np.arange(2*N),[2*u,2*u+1]);hsu=H[np.ix_(keep,keep)];hu=H[np.ix_(keep,[2*u,2*u+1])];vr=[int(np.flatnonzero(keep==2*v)[0]),int(np.flatnonzero(keep==2*v+1)[0])]
 mx=0.;tested=0
 for m,em in enumerate(E):
  if pi[u,m]<1e-10:continue
  # Ratio identity away from deleted eigenvalues; exclude numerically ill-conditioned solves only.
  A=hsu-em*np.eye(len(keep));
  if np.linalg.cond(A)>1e10:continue
  R=np.linalg.solve(A,hu)[vr,:];err=np.linalg.norm(U[2*v:2*v+2,m]+R@U[2*u:2*u+2,m]);mx=max(mx,float(err));tested+=1
  assert pi[u,m]*pi[v,m]<=pi[u,m]*min(1.,np.linalg.norm(R,2)**2)+1e-9
 assert tested>0 and mx<1e-6
 assert np.linalg.norm(K-1j*(H@Z-Z@H))<1e-12
 kd=U.conj().T@K@U;zd=U.conj().T@Z@U;de=abs(E[:,None]-E[None,:]);opp=(E[:,None]<0)!=(E[None,:]<0)
 assert np.linalg.norm(kd-1j*(E[:,None]-E[None,:])*zd)<1e-8
 r=1.;mask=(de>0)&(de<=r)&opp;mass=float(np.sum(abs(kd[mask])**2/de[mask])/(2*N));vari=(np.sum(abs(zd)**2,axis=1)-abs(np.diag(zd))**2);mb=float(r*np.sum(vari[abs(E)<=r])/(2*N));assert mass<=mb+1e-10
 delta=.3;pd=hs(P-P0);pb=np.sqrt(np.count_nonzero(abs(E0)<=delta)/N+np.dot(pot,pot)*2/(N*delta**2));assert pd<=pb+1e-10
 tau=.2;eta=.4;f=expit(-E/tau);thermal_mis=np.sum(abs((E<0)-f))/N;kerr=abs(kubo(E,U,K,D,f,eta)-kubo(E,U,K,D,(E<0).astype(float),eta));kb=thermal_mis*(1+2/eta)/eta;assert kerr<=kb+1e-10
 T=.12;V=expm(-1j*T*H);V0=expm(-1j*T*H0);ue=hs(V-V0);ub=np.sqrt(2*np.dot(pot,pot)/N)*T;assert ue<=ub+1e-10
 # Actual two-segment Peierls drive and normalized axial excess; use a bounded Hermitian local proxy for W.
 Hf,_,_=model(sites,pot,flux,.07);Hf0,_,_=model(sites,np.zeros(N),flux,.07);Pf=projector(Hf);Pf0=projector(Hf0);Uf=expm(-1j*T/2*Hf)@expm(-1j*T/2*H);Uf0=expm(-1j*T/2*Hf0)@expm(-1j*T/2*H0)
 W=K.copy();W/=max(1,np.linalg.norm(W,2));Ax=lambda X,Y,Z0:np.trace(W@(X@Y@X.conj().T-Z0)).real/N
 ae=abs(Ax(Uf,P,Pf)-Ax(Uf0,P0,Pf0));ab=np.sqrt(2)*(pd+hs(Pf-Pf0))+2*np.sqrt(2)*ub;assert ae<=ab+1e-10
 rows.append(dict(sigma=sigma,flux=flux,deleted_identity_max=mx,deleted_tests=tested,optical_mass=mass,optical_variance_bound=mb,projection_error=pd,projection_bound=pb,kubo_error=kerr,kubo_bound=kb,propagator_error=ue,propagator_bound=ub,driven_observable_error=ae,driven_observable_bound=ab))
# 4: independently integrate actual clean crossing protocols with high-accuracy ODE.
# The chosen excursion and root-centered start ensure the two crossings occur.
ax=[];exc=.04
for k,w in [(0.,0.),(.3,.9),(1.2,2.5)]:
 q=root(k,w)
 for sign in [-1,1]:
  qi=sign*q-exc/2;qf=qi+exc;h0=block(k,qi,w);hf=block(k,qf,w);P=projector(h0);Pf=projector(hf)
  for T in [2.,40.]:
   def rhs(s,y):
    u=y.reshape(8,8);x=s/T;phase=exc*(3*x*x-2*x*x*x);return (-1j*block(k,qi+phase,w)@u).reshape(-1)
   sol=solve_ivp(rhs,[0,T],np.eye(8,dtype=complex).reshape(-1),method='DOP853',rtol=2e-10,atol=2e-12);assert sol.success
   u=sol.y[:,-1].reshape(8,8);err=np.linalg.norm(u.conj().T@u-np.eye(8),2);assert err<1e-7
   excess=-sign*np.trace(u@P@u.conj().T-Pf).real
   assert abs(excess+1)<1e-6 # trace is fixed by rank change; separately check excitation leakage below
   n_e=np.trace((np.eye(8)-Pf)@u@P@u.conj().T).real;n_h=np.trace(Pf@(np.eye(8)-u@P@u.conj().T)).real
   leakage=n_h if sign==1 else n_e
   ax.append(dict(k=k,w=w,sign=sign,T=T,unitarity_error=err,node_weighted_excess=excess,opposite_excitation_leakage=leakage))
result=dict(units='t=a=e=hbar=1',q_min=float(qmin),q_max=float(qmax),slope_analytic_lower=float(vstar),drude_analytic_lower=float(vstar/(4*np.pi)),clean_DOS_bound_constant=float(C0),grid_points=len(slopes),grid_min_slope=float(min(slopes)),grid_mean_drude=float(np.mean(slopes)/(4*np.pi)),max_root_error=float(rerr),max_det_error=float(derr),max_trace_error=float(trerr),thermal=thermal,geometric_sums=geom,open_box_tests=rows,clean_drive_tests=ax,scope='Floating-point cross-checks only. No fixed-disorder metallic dc extrapolation; grid Drude quadrature not a certified integral.')
(ROOT/'data/r18_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k not in ['thermal','geometric_sums','open_box_tests','clean_drive_tests']},indent=2));print('PASS:',len(rows),'open-box cases;',len(ax),'ODE crossing checks;',len(thermal),'thermal integrals;',len(geom),'geometric sums.')
