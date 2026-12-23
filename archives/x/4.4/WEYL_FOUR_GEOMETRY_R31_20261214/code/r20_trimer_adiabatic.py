"""R20 deterministic finite-matrix tests, not an infinite-volume proof.
Units hbar=t=a=e=1; forced rare events do not estimate their probabilities.
"""
import numpy as np
from scipy.linalg import eigh
from scipy.special import log_ndtr
from scipy.integrate import quad
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261125)
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]],complex);sz=np.diag([1.,-1.]);I=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2]
sites=[(x,y,z) for x in range(3) for y in range(3) for z in range(5)];ids={p:i for i,p in enumerate(sites)};N=len(sites);n=2*N
z=np.repeat([p[2] for p in sites],2); Z=np.diag(z); dz=z[:,None]-z[None,:]
core=[(1,1,j) for j in (1,2,3)]
shell=sorted({q for p in core for j in range(3) for sign in [-1,1] for q in [tuple(p[k]+sign*(j==k) for k in range(3))] if q not in core});assert len(shell)==14
C=np.array([2*ids[q]+a for q in shell for a in range(2)])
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
def l2(A):return np.linalg.norm(A,'fro')/np.sqrt(N)
rare=[]
for b,sig,phi,flux in [(1/8,.3,.3,np.pi/2),(.05,1.,-.7,.73),(.02,20.,.5,np.pi/2),(.005,128.,-.2,0.)]:
 h=.5;m=h*h/b-b;delta=b*b/64;c=b*b/256;M=3+1280/b**2
 pot=sig*rng.normal(size=N)
 for p,center in zip(core,[2+b,2+m,2+b]):pot[ids[p]]=center+rng.uniform(-delta,delta)
 for p in shell:pot[ids[p]]=M+rng.uniform(0,50)
 H,K=model(pot,phi,flux);E,U=eigh(H);F=[];Q=[];err=[];res=[]
 norm=(1+2*b*b/h**2)**(-.5)
 for sign,coeff in [(-1,np.array([1/np.sqrt(2),-np.sqrt(2)*b/h,1/np.sqrt(2)])*norm),(1,np.array([1/np.sqrt(2),0.,-1/np.sqrt(2)]))]:
  f=np.zeros(n,complex)
  for j,p in enumerate(core):f[2*ids[p]]=coeff[j]*np.exp(-1j*j*phi)
  corr=np.zeros(n,complex);corr[C]=-(H@f)[C]/(np.diag(H)[C]-sign*b)
  r=np.linalg.norm((H-sign*b*np.eye(n))@(f+corr));assert np.linalg.norm(corr)<=c+1e-12 and r<=delta+5*c+1e-10
  P=proj(E,U,abs(E-sign*b)<=b/4);er=np.linalg.norm(f-P@f);assert er<=c+4*(delta+5*c)/b+1e-8
  F.append(f);Q.append(P);err.append(float(er));res.append(float(r))
 fm,fp=F;qm,qp=Q;bare=abs(fp.conj()@K@fm);mat=abs(fp.conj()@qp@K@qm@fm);assert abs(bare-2*b*norm)<1e-12 and mat>=b-1e-9
 Kd=U.conj().T@K@U;gap=E[None,:]-E[:,None];mask=(abs(E[:,None]+b)<=b/4)&(abs(E[None,:]-b)<=b/4)
 mass=np.sum(abs(Kd[mask])**2/gap[mask])/N;assert mass>=2*b/(5*N)-1e-9
 # Rigorous analytic lower bound on log probability, evaluated in floating point.
 def log_interval_lower(center):return np.log(2*delta/(sig*np.sqrt(2*np.pi)))-(abs(center)+delta)**2/(2*sig**2)
 logp=2*log_interval_lower(2+b)+log_interval_lower(2+m)+14*log_ndtr(-M/sig)
 rare.append(dict(b=b,sigma=sig,phase=phi,flux=flux,shell_threshold=M,projection_errors=err,residuals=res,bare_current=float(bare),projected_current=float(mat),current_lower=b,optical_mass=float(mass),log10_event_probability_lower_estimate=float(logp/np.log(10))))

checks=[];ramps=[]
for sigma in [.5,10.,128.,256.]:
 pot=sigma*rng.normal(size=N);H,K=model(pot);E,U=eigh(H);P=proj(E,U,E<0);D=-1j*dz*P;D2=-dz**2*P;B=-(K@P-P@K);L_D=H@D-D@H;assert l2(L_D-B)<1e-9
 assert l2(D-P@D-D@P)<1e-10
 De=U.conj().T@D@U;Be=U.conj().T@B@U;omega=E[:,None]-E[None,:];assert l2(Be-omega*De)<1e-9
 ke=U.conj().T@K@U;occ=E<0;opposite=(occ[:,None]!=occ[None,:]);ab=abs(omega);weights=np.zeros_like(ab);weights[opposite]=abs(ke[opposite])**2/(2*N*ab[opposite]);mB=abs(Be)**2/N;assert np.max(abs(mB-2*ab*weights))<1e-9
 M1,M2=l2(D),l2(D2);md=abs(De)**2/N;phi=.27
 checks.append(dict(sigma=sigma,commutator_error=l2(L_D-B),optical_bridge_max_error=float(np.max(abs(mB-2*ab*weights))),M1=M1,M2=M2,opposite_block_error=l2(D-P@D-D@P)))
 for T in [1.,10.,100.]:
  d=T**(-.4);Y=(De/(d+1j*omega));Y=U@Y@U.conj().T;residual=l2(d*Y);assert abs(residual-np.sqrt(np.sum(md*d*d/(d*d+omega**2))))<1e-10
  # Exact gauge rotating-frame Hamiltonian for a linear ramp on an open box.
  Er,Ur=eigh(H-phi*Z/T);G=np.exp(-1j*phi*z);V=unit(Er,Ur,T);Ud=G[:,None]*V;Pphi=G[:,None]*P*G.conj()[None,:];err=l2(Ud@P@Ud.conj().T-Pphi)
  bound=abs(phi)*(residual+2*M1/(T*d)+abs(phi)/T*(M2/d+2*M1/d**2));assert err<=bound+1e-8
  # Exact finite-matrix derivative of the gauge-conjugated resolvent.
  yp=l2(-1j*dz*Y);assert yp<=M2/d+2*M1/d**2+1e-9
  ramps.append(dict(sigma=sigma,T=T,cutoff=d,projector_error=err,finite_spectral_residual=residual,bound=bound,resolvent_derivative=yp))
scalar=[]
for d in [.01,.1,1.,10.]:
 val=quad(lambda x:2*d*d*x*x/(d*d+x*x)**2,0,np.inf,epsabs=1e-11)[0];assert abs(val-np.pi*d/2)<1e-10
 scalar.append(dict(d=d,integral=val,formula=np.pi*d/2))
result=dict(scope='Analytic thermodynamic proofs in paper; independent floating-point finite-matrix tests only. Forced configurations are not Monte Carlo event estimates. Finite ramp bounds use the exact finite spectral residual, not an assumed infinite-volume rate.',units='t=a=e=hbar=1',trimer=rare,commutator=checks,ramp=ramps,scalar=scalar)
(ROOT/'data/r20_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS',len(rare),'trimers;',len(checks),'commutator/measure bridges;',len(ramps),'ramps;',len(scalar),'integrals')
print('min current/lower:',min(x['projected_current']/x['b'] for x in rare))
