"""R21 finite matrix / scalar identity cross-checks. Units t=a=e=hbar=1.
No infinite-volume dc extrapolation; the Gaussian Wegner bound is an
expectation statement, not tested as a deterministic finite-sample bound.
"""
import json
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.integrate import quad
ROOT=Path(__file__).resolve().parents[1]
rng=np.random.default_rng(20261127)
sx=np.array([[0,1],[1,0]],complex);sy=np.array([[0,-1j],[1j,0]],complex);sz=np.diag([1.,-1.]);I=np.eye(2)
hops=[(sz-1j*sx)/2,(sz-1j*sy)/2,sz/2];G=35/32
sites=[(x,y,z) for x in range(3) for y in range(2) for z in range(4)];ids={p:i for i,p in enumerate(sites)};N=len(sites);n=2*N
z=np.repeat([p[2] for p in sites],2);Z=np.diag(z);dz=z[:,None]-z[None,:]
def model(pot,flux):
 H=np.zeros((n,n),complex);K=H.copy();D2=H.copy()
 for p,i in ids.items():
  a=slice(2*i,2*i+2);H[a,a]=pot[i]*I-2*sz
  for j in range(3):
   q=tuple(p[k]+(k==j) for k in range(3))
   if q not in ids:continue
   b=slice(2*ids[q],2*ids[q]+2);T=hops[j]*np.exp(1j*flux*p[0]*(j==1))
   H[a,b]=T;H[b,a]=T.conj().T
   if j==2:K[a,b]=1j*T;K[b,a]=K[a,b].conj().T;D2[a,b]=-T;D2[b,a]=-T.conj().T
 return H,K,D2
def f(E,eps):
 y=np.clip(E/eps,-1.,1.)
 return np.clip(.5-G*(y-y**3+3*y**5/5-y**7/7),0.,1.)
def g(E,eps):
 y=np.clip(E/eps,-1.,1.);return G/eps*(1-y*y)**3
def divided(E,eps):
 ff=f(E,eps);delta=E[None,:]-E[:,None];df=ff[:,None]-ff[None,:]
 return np.divide(df,delta,out=np.broadcast_to(g(E,eps)[:,None],delta.shape).copy(),where=abs(delta)>1e-13)
def l1(A,norm):return np.linalg.svd(A,compute_uv=False).sum()/norm
def l2(A,norm):return np.linalg.norm(A,'fro')/np.sqrt(norm)
def fun(U,F):return (U*F)@U.conj().T
def unit(E,U,T):return fun(U,np.exp(-1j*T*E))
rows=[];ramps=[]
for sigma,eps,flux in [(.1,.4,np.pi/2),(.5,.8,np.pi/2),(2.,1.1,.7),(128.,2.,np.pi/2)]:
 H,K,Hpp=model(sigma*rng.normal(size=N),flux);E,U=eigh(H);ke=U.conj().T@K@U;F=fun(U,f(E,eps));P=fun(U,(E<0).astype(float));D=-1j*dz*F;D2=-dz**2*F;De=U.conj().T@D@U;q=divided(E,eps);w=E[:,None]-E[None,:];freq=abs(w)
 err=l2(De+q*ke,N);assert err<1e-9
 assert q.min()>-1e-10 and q.max()<=G/eps+1e-10
 opt=q*abs(ke)**2/(2*N);mass=opt.sum();sumerr=abs(mass-np.trace(F@Hpp).real/(2*N));assert sumerr<1e-9
 M1=l2(D,N);M2=l2(D2,N);assert M1*M1<=2*G/eps*mass+1e-9
 opp=(E[:,None]<0)!=(E[None,:]<0);sharp=np.divide(abs(ke)**2*opp,2*N*freq,out=np.zeros_like(freq),where=freq>1e-13)
 endpoint=l1(F-P,N);b=1.3*eps
 S=lambda m:np.sum(2*b/(b*b+freq*freq)*m)
 diff=b*abs(S(opt)-S(sharp));cb=endpoint*(1+2/b);assert diff<=cb+1e-9
 r=eps;rank=np.count_nonzero(abs(E)<=2*eps)/N;lowmass=opt[freq<=r].sum()
 rows.append(dict(sigma=sigma,epsilon=eps,flux=flux,derivative_error=err,optical_sum_error=sumerr,optical_mass=mass,sharp_smoothing_error=endpoint,abel_difference=float(diff),abel_comparison_bound=float(cb),M1=M1,M2=M2,window_trace=rank))
 phi=.31
 for T in [3.,30.,300.]:
  d=T**(-.35);Y=De/(d+1j*w);R=d*Y;low=np.where(freq<=r,R,0);high=R-low
  assert np.linalg.norm(low[abs(E)>2*eps])<1e-9
  assert l1(low,N)<=np.sqrt(rank*2*G/eps*lowmass)+1e-9
  assert l1(high,N)<=np.sqrt(2)*d/r*M1+1e-9
  Rbound=np.sqrt(rank*2*G/eps*lowmass)+np.sqrt(2)*d/r*M1
  Er,Ur=eigh(H-phi*Z/T);gauge=np.exp(-1j*phi*z);Ud=gauge[:,None]*unit(Er,Ur,T);Pphi=gauge[:,None]*P*gauge.conj()[None,:]
  error=l1(Ud@P@Ud.conj().T-Pphi,N)
  integration=np.sqrt(2)/T*(2*M1/d+abs(phi)*(M2/d+2*M1/d**2))
  bound=2*endpoint+abs(phi)*(l1(R,N)+integration);splitbound=2*endpoint+abs(phi)*(Rbound+integration)
  assert error<=bound+1e-8 and bound<=splitbound+1e-8
  ramps.append(dict(sigma=sigma,T=T,d=d,sharp_ramp_error=float(error),bound=float(bound),split_bound=float(splitbound),residual_trace_norm=float(l1(R,N)),residual_split_bound=float(Rbound)))
# A clean magnetic Bloch block has a nontrivial diagonal current; unlike open
# boxes, it tests the equal-energy term in the joint spectral formula.
blocks=[]
for k,w0,p,eps in [(0.,.2,.5,.6),(.3,.9,.6,.8),(1.2,2.5,.75,1.),(.6,1.3,.9,1.3)]:
 H=np.zeros((8,8),complex)
 for x in range(4):
  a=slice(2*x,2*x+2);b=slice(2*((x+1)%4),2*((x+1)%4)+2)
  H[a,a]=np.sin(k+np.pi*x/2)*sy+(np.cos(k+np.pi*x/2)+np.cos(p)-2)*sz
  H[a,b]=hops[0]*np.exp(1j*w0*(x==3));H[b,a]=H[a,b].conj().T
 K=np.kron(np.eye(4),-np.sin(p)*sz);E,U=eigh(H);ke=U.conj().T@K@U;q=divided(E,eps);eq=abs(E[:,None]-E[None,:])<=1e-13;J=np.where(eq,ke,0);diag=np.where(eq,-q*ke,0)
 mass=np.sum(q*abs(J)**2)/(2*4);direct=np.trace(np.diag(g(E,eps))@J.conj().T@J).real/(2*4);traceg=np.sum(g(E,eps))/4;bound=np.sqrt(2*traceg*mass)
 assert abs(mass-direct)<1e-12 and l1(diag,4)<=bound+1e-12 and np.linalg.norm(diag+np.diag(g(E,eps))@J)<1e-12
 assert mass>0
 blocks.append(dict(k=k,twist=w0,qz=p,epsilon=eps,diagonal_optical_mass=float(mass),diagonal_trace_norm=float(l1(diag,4)),cauchy_bound=float(bound)))
assert abs(quad(lambda y:G*(1-y*y)**3,-1,1)[0]-1)<1e-14
# Exact powers of x in the rate proof, with T^{-1}=x^{17/4}.
powers=[Q(1,4),Q(7,4)-1-Q(1,2),Q(17,4)-Q(1,2)-Q(7,4),Q(17,4)-2-Q(7,4),Q(17,4)-Q(1,2)-2*Q(7,4)]
assert min(powers)==Q(1,4) and Q(4,17)*min(powers)==Q(1,17)
result=dict(scope='Independent floating-point finite matrix and exact rational exponent checks only; no thermodynamic extrapolation. Finite tests use actual sample window ranks, not the expected Gaussian bound.',units='t=a=e=hbar=1',open_box_identities=rows,ramps=ramps,clean_magnetic_diagonal=blocks,profile_normalization='PASS',exact_rate_powers=[str(x) for x in powers],checks=len(rows)+len(ramps)+len(blocks)+2)
(ROOT/'data/r21_verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS',result['checks'],'grouped tests')
print('max derivative error',max(x['derivative_error'] for x in rows),'max optical sum error',max(x['optical_sum_error'] for x in rows))
print('min nonzero clean diagonal mass',min(x['diagonal_optical_mass'] for x in blocks))
