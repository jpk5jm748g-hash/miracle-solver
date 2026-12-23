"""R19 independent finite-dimensional checks (not a thermodynamic proof).
Units t=a=e=hbar=1. Forced rare-event configurations test deterministic bounds.
"""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
from scipy.special import log_ndtr, sici
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(191125)
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]],complex); sz=np.diag([1.,-1.]); I=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
sites=[(x,y,z) for x in range(3) for y in range(3) for z in range(4)]; ids={p:i for i,p in enumerate(sites)};N=len(sites); n=2*N
u=(1,1,1);v=(1,1,2);core=[u,v]
shell=sorted({q for p in core for j in range(3) for s in [-1,1] for q in [tuple(p[k]+s*(j==k) for k in range(3))] if q not in core}); assert len(shell)==10 and all(q in ids for q in shell)
C=np.array([2*ids[q]+a for q in shell for a in range(2)]);delta=1/128;c=3/1019;alpha=1/32+63/1019

def model(pot,phi=0.,flux=np.pi/2):
 H=np.zeros((n,n),complex);K=H.copy()
 for p,i in ids.items():
  a=slice(2*i,2*i+2);H[a,a]=pot[i]*I-2*sz
  for j in range(3):
   q=tuple(p[k]+(k==j) for k in range(3))
   if q not in ids:continue
   b=slice(2*ids[q],2*ids[q]+2);T=hops[j]*np.exp(1j*(flux*p[0]*(j==1)+phi*(j==2)))
   H[a,b]=T;H[b,a]=T.conj().T
   if j==2:K[a,b]=1j*T;K[b,a]=K[a,b].conj().T
 return H,K

def proj(E,U,mask):return (U*mask)@U.conj().T

def unit(E,U,T):return (U*np.exp(-1j*E*T))@U.conj().T

rare=[]
for case,(sigma,phi,flux) in enumerate([(0.2,0.,np.pi/2),(1.,.4,np.pi/2),(10.,-.7,np.pi/2),(128.,.8,0.7),(512.,-.9,0.),(1000.,.2,np.pi/2)]):
 pot=sigma*rng.normal(size=N)
 for q in core:pot[ids[q]]=2+rng.uniform(-delta,delta)
 for q in shell:pot[ids[q]]=512+rng.uniform(0,50)
 H,K=model(pot,phi,flux);E,U=eigh(H);modes=[];Qs=[];errors=[];residuals=[]
 for sign in [-1,1]:
  f=np.zeros(n,complex);f[2*ids[u]]=1/np.sqrt(2);f[2*ids[v]]=sign*np.exp(-1j*phi)/np.sqrt(2);em=sign/2
  coupling=(H@f)[C];assert abs(np.linalg.norm(coupling)-1.5)<1e-12
  d=np.array([pot[ids[q]]+(-2 if a==0 else 2) for q in shell for a in range(2)])
  corr=np.zeros(n,complex);corr[C]=-coupling/(d-em);psi=f+corr
  residual=np.linalg.norm(H@psi-em*psi);assert np.linalg.norm(corr)<=c+1e-12 and residual<=delta+5*c+1e-12
  Q=proj(E,U,abs(E-em)<=.25);err=np.linalg.norm(f-Q@f);assert err<=alpha+1e-10
  modes.append(f);Qs.append(Q);errors.append(float(err));residuals.append(float(residual))
 fm,fp=modes;Qm,Qp=Qs;mat=abs(fp.conj()@Qp@K@Qm@fm);hs=np.linalg.norm(Qp@K@Qm,'fro')**2
 assert mat>=.25-1e-10 and hs>=1/16-1e-10
 kd=U.conj().T@K@U;de=E[None,:]-E[:,None];mask=(E[:,None]>=-.75)&(E[:,None]<=-.25)&(E[None,:]>=.25)&(E[None,:]<=.75)
 optical=float(np.sum(abs(kd[mask])**2/de[mask])/N);assert optical>=1/(24*N)-1e-10
 # probability in logarithmic form; factor out midpoint log-density to avoid underflow
 logcore=-.5*(2/sigma)**2-np.log(sigma*np.sqrt(2*np.pi))+np.log(quad(lambda d:np.exp(-(4*d+d*d)/(2*sigma**2)),-delta,delta,epsabs=1e-13)[0]);logp=2*logcore+10*log_ndtr(-512/sigma)
 rare.append(dict(case=case,sigma=sigma,phase=phi,flux=flux,forced_event=True,projection_errors=errors,residuals=residuals,current_element=float(mat),hs_squared=float(hs),optical_mass=optical,log10_event_probability=float(logp/np.log(10))))

weak=[]
H0,K0=model(np.zeros(N));E0,U0=eigh(H0);P0=proj(E0,U0,E0<0)
for sigma in [.001,.03,.3,2.]:
 V=sigma*rng.normal(size=N);H,K=model(V);E,U=eigh(H);P=proj(E,U,E<0);ov=abs(U.conj().T@U0)**2;mis=(E[:,None]<0)!=(E0[None,:]<0);b=np.sum(ov*mis,axis=0);weights=np.sum(abs(U0)**2*np.repeat(V*V,2)[:,None],axis=0);bound=np.ones(n);nz=abs(E0)>1e-13;bound[nz]=np.minimum(1,weights[nz]/E0[nz]**2)
 err=np.linalg.norm(P-P0,'fro')**2/N;assert np.max(b-bound)<1e-9 and abs(err-np.sum(b)/N)<1e-10
 weak.append(dict(sigma=sigma,projection_squared=float(err),deterministic_energy_resolved_bound=float(bound.sum()/N),max_mismatch_excess=float(np.max(b-bound))))

# Independent analytical density and finite atom kernel checks.
scalar=[]
for T in [1.,10.,100.,1000.]:
 D=quad(lambda x: T*np.sinc(x*T/(2*np.pi))**2,0,1,epsabs=1e-10,limit=500)[0]
 formula=2*(sici(T)[0]-(1-np.cos(T))/T)
 assert abs(D-formula)<1e-9
 eta=1/T;A=quad(lambda x:2*eta/(eta*eta+x*x),0,1,epsabs=1e-10,limit=500)[0];assert abs(A-2*np.arctan(1/eta))<1e-9
 scalar.append(dict(T=T,uniform_density_step=float(D),abel_at_inverse_T=float(A),limit=float(np.pi)))
for eta in [.1,1.,10.]:
 freqs=np.array([0.,.2,1.2]);weights=np.array([.04,.07,.09]);A=np.sum(2*eta*weights/(eta*eta+freqs*freqs))
 def D(T):return float(T*np.sum(weights*np.sinc(freqs*T/(2*np.pi))**2))
 val=quad(lambda x:np.exp(-x)*x*D(x/eta),0,80,epsabs=1e-10,limit=1000)[0];assert abs(A-val)<1e-8
 scalar.append(dict(eta=eta,abel=float(A),laplace_step=float(val)))

# Actual finite two-segment Peierls ramps, followed by static hold. W is a bounded
# axial proxy, not the thermodynamic R18 node-window coefficient.
axial=[]
for sigma in [.2,2.,20.]:
 pot=sigma*rng.normal(size=N);Hi,Ki=model(pot);Hf,Kf=model(pot,.23);Ei,Ui=eigh(Hi);Ef,Uf=eigh(Hf);Pi=proj(Ei,Ui,Ei<0);Pf=proj(Ef,Uf,Ef<0)
 Ud=unit(Ef,Uf,.6)@unit(Ei,Ui,.6);X=Ud@Pi@Ud.conj().T-Pf;W=Kf/max(1,np.linalg.norm(Kf,2));Xe=Uf.conj().T@X@Uf;We=Uf.conj().T@W@Uf;omega=Ef[:,None]-Ef[None,:];zero=abs(omega)<1e-11;stat=np.sum((We.T*Xe)[zero]).real/N
 for T in [.2,2.,10.]:
  g=np.exp(-1j*omega*T/2)*np.sinc(omega*T/(2*np.pi));av=np.sum(We.T*Xe*g).real/N;d=.4;lo=(abs(omega)<=d)&(~zero);hi=abs(omega)>d;m=abs(Xe)**2/N;bound=np.sqrt(2*(m[lo].sum()+4*m[hi].sum()/(T*d)**2));assert abs(av-stat)<=bound+1e-10
  direct=quad(lambda s:np.sum(We.T*Xe*np.exp(-1j*omega*s)).real/N,0,T,epsabs=2e-10,limit=1000)[0]/T;assert abs(direct-av)<1e-9
  axial.append(dict(sigma=sigma,hold=T,mean=float(av),stationary_projection=float(stat),error_bound=float(bound),quadrature=float(direct)))
result=dict(scope='Analytic proof in manuscript; floating-point checks only; forced rare events, no empirical event rate or dc extrapolation.',units='t=a=e=hbar=1',alpha=alpha,rare_event_tests=rare,projection_tests=weak,scalar_tests=scalar,hold_tests=axial)
(ROOT/'data/r19_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS:',len(rare),'rare-event matrices;',len(weak),'projection ledgers;',len(scalar),'scalar kernels;',len(axial),'driven hold means.')
print('alpha',alpha,'min projected current',min(x['current_element'] for x in rare),'max projection error',max(max(x['projection_errors']) for x in rare))
