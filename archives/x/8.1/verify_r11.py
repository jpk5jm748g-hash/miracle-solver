"""R11 independent local arithmetic, not an external solver or material simulation."""
from pathlib import Path
from fractions import Fraction as F
from functools import lru_cache
import numpy as np, math,json,zipfile
from scipy.linalg import expm
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
P=Path(__file__).resolve().parent
rng=np.random.default_rng(20261214)
@lru_cache(None)
def profiles(m):
 if m==1:return {(0,)}
 return {tuple(sorted([x+1 for x in u+v])) for i in range(1,m) for u in profiles(i) for v in profiles(m-i)}
def score(a,tau,d):return sum(a*(1-a)**j*tau**x for j,x in enumerate(d))
def comb(a,tau,m):
 b=a
 for _ in range(m-1):b=a*tau+(1-a)*tau*b
 return b
cnt=0
for den in [5,8,11]:
 for a in [F(i,den) for i in range(1,den)]:
  for tau in [F(1,3),F(2,3),F(9,10),F(999,1000),F(1)]:
   if a<tau/(1+tau):continue
   for m in range(1,11):
    v=comb(a,tau,m)
    assert all(score(a,tau,d)<=v for d in profiles(m));cnt+=len(profiles(m))
a=19728125127/20000000000; r=1-a; N=10000; Y=.99; target=Y**(1/N)
threshold=target/(a+r*target)
scenarios=[]
for tau in [1,0.9999999,0.999999,threshold]:
 c=a*tau/(1-r*tau); sup=max(a,c)
 rows=[]
 for m in [1,2,3,4,5,8,12]:
  v=float(comb(a,tau,m));rows.append(dict(m=m,per_output=v,joint=v**N))
 scenarios.append(dict(tau=tau,sup=sup,sup_joint=sup**N,finite=rows))
# Uniform-power attenuation robust length. Grid diagnostic and independent bounded optimizer.
def robust(lo,hi,alpha):
 Lbal=1/(lo+hi);Ls=math.atan2(2*math.pi*lo,alpha)/(math.pi*lo)
 L=min(Lbal,Ls);return L,math.exp(-alpha*L)*math.sin(math.pi*lo*L)**2
def min_transfer(L,lo,hi,alpha):
 x,y=lo*L,hi*L
 if math.ceil(x)<=y:return 0.
 return math.exp(-alpha*L)*min(math.sin(math.pi*x)**2,math.sin(math.pi*y)**2)
err=0.;maxviol=0.
for _ in range(150):
 lo=float(np.exp(rng.uniform(-4,1)));hi=lo*(1+float(rng.uniform(0,3)));alpha=float(np.exp(rng.uniform(-8,3)))
 L,p=robust(lo,hi,alpha)
 opt=minimize_scalar(lambda t:-min_transfer(t,lo,hi,alpha),bounds=(1e-12,1/(lo+hi)),method='bounded',options={'xatol':1e-12})
 err=max(err,abs(-opt.fun-p));
 for z in rng.uniform(0,10/lo,200):maxviol=max(maxviol,min_transfer(z,lo,hi,alpha)-p)
print("coupler diagnostic",err,maxviol);assert err<1e-6 and maxviol<1e-10
sample_lo=.014652073946392452;sample_hi=.015615347878920272
coupler=[dict(alpha=x,L=robust(sample_lo,sample_hi,x)[0],worst_model=robust(sample_lo,sample_hi,x)[1]) for x in [0.,.001,.01,.1,1.]]
# Exact longitudinal H=omega*n*e, damping only, not JC device.
def longitudinal(k,g,T):
 c=np.exp(-g*T/2);q=np.exp(-k*T);w=np.pi/T
 f0=(1-c)/2; f1=(1+c*q-c*k*k*(1+q)/(k*k+w*w))/2
 good=q*(1+c)/2
 return f0,f1,good
long_err=0.
for _ in range(100):
 k,g,T=rng.uniform(0,3,3);c=np.exp(-g*T/2);q=np.exp(-k*T)
 f0,f1,good=longitudinal(k,g,T)
 integral=quad(lambda u:k*np.exp(-k*u)*(1-c*np.cos(np.pi*u/T))/2,0,T,epsabs=1e-13)[0]
 long_err=max(long_err,abs(f1-(good+integral)))
 assert 0<=good<=f1<=1
# Actual composite JC pulse in finite invariant space: oscillator 0..3 accommodates
# leakage after the intermediate local rotation. Units g=1. Instantaneous ideal local gates.
I2=np.eye(2);I4=np.eye(4);A=np.diag(np.sqrt(np.arange(1,4)),1).astype(complex);S=np.array([[0,1],[0,0]],complex)
aop=np.kron(I2,A);sop=np.kron(S,I4);n=aop.conj().T@aop;e=sop.conj().T@sop
Yp=np.array([[0,-1j],[1j,0]]);Z=np.diag([1.,-1.]);qprior=.98739365
jcs=[]
for label,m,nn,sgn in [('R10 family k=2',6,8,1),('shortest exact-revival pair',3,4,-1)]:
 l=math.sqrt(2*m*m-nn*nn);T=math.pi*math.sqrt(nn*nn-m*m);delta=sgn*2*math.pi*l/T
 chi=(nn*math.pi+delta*T/2)%(2*math.pi)
 u1=(-1)**m*np.exp(-1j*delta*T/2);V=expm(-1j*chi*Z/2);R=expm(-1j*math.acos(1/math.tan(chi/2)**2)*Yp/2);W=R@V@R.conj().T@V
 vv,vec=np.linalg.eig(W);probe=(vec[:,0]+vec[:,1])/np.sqrt(2);flagv=W@probe;flag=np.kron(np.outer(flagv,flagv.conj()),I4);one=np.kron(I2,np.diag([0,1,0,0]));goodop=flag@one
 C=np.kron(np.diag([1,np.conj(u1)]),np.diag([np.conj(u1)**j for j in range(4)]));H=delta*e+aop@sop.conj().T+aop.conj().T@sop
 Rfull=np.kron(R,I4)
 def liouv(k,g):
  dim=8;I=np.eye(dim);L=-1j*(np.kron(I,H)-np.kron(H.T,I))
  for J in [np.sqrt(k)*aop,np.sqrt(g)*sop]:
   Q=J.conj().T@J;L+=np.kron(J.conj(),J)-.5*(np.kron(I,Q)+np.kron(Q.T,I))
  return expm(L*T)
 def unit(r,U):return U@r@U.conj().T
 def expect(r,A):return float(np.trace(r@A).real)
 for k,g in [(0.,0.),(1e-8,1e-8),(1e-7,1e-7),(1e-6,1e-6),(1e-5,1e-5),(1e-4,1e-4),(1e-6,0.),(0.,1e-6)]:
  M=liouv(k,g);out=[]
  for j in [0,1]:
   v=np.kron(probe,I4[:,j]);rho=np.outer(v,v.conj())
   def pulse(r):return unit((M@r.reshape(-1,order='F')).reshape((8,8),order='F'),C)
   rho=unit(pulse(unit(pulse(rho),Rfull.conj().T)),Rfull)
   assert abs(np.trace(rho)-1)<1e-10 and np.linalg.eigvalsh(rho).min()>-1e-10
   out.append(dict(initial=j,flag=expect(rho,flag),joint_good=expect(rho,goodop),final_one=expect(rho,one),final_ge2=expect(rho,np.kron(I2,np.diag([0,0,1,1])))))
  if k==g==0:
   assert abs(out[0]['flag'])<1e-10 and abs(out[1]['joint_good']-1)<1e-10
  a_flag=(1-qprior)*out[0]['flag']+qprior*out[1]['flag'];joint=(1-qprior)*out[0]['joint_good']+qprior*out[1]['joint_good'];posterior=joint/a_flag
  pi=posterior;req=target/pi
  tau_req=(req/(a_flag+(1-a_flag)*req)) if req<=1 else None
  jcs.append(dict(protocol=label,m=m,n=nn,chi=chi,delta_over_g=delta,rotation=math.acos(1/math.tan(chi/2)**2),kappa_over_g=k,gamma_over_g=g,pulse_gT=T,total_gT=2*T,rows=out,flag_probability=a_flag,posterior_final_one=pi,posterior_only_10k=pi**N,required_tau_infinite=tau_req,passes_posterior_only=pi>=target))
# Compare new recovered finite-cell data; never extrapolate an isolated defect from two cells.
spin2=json.loads((P/'github_raw_r10/r10-fifth-vacancy-spin-2-raw/vacancy.json').read_text())
spin0=json.loads((P/'github_raw_r11/recovered_spin0/vacancy.json').read_text())
spin=[dict(n=x['n'],spin0_free_Ha=y['free_Ha'],spin2_free_Ha=x['free_Ha'],delta_eV=(y['free_Ha']-x['free_Ha'])*27.211386245988) for x,y in zip(spin2['rows'],spin0['rows'])]
out=dict(comb_exact_profile_comparisons=cnt,a=a,target_single=target,threshold_tau=threshold,scenarios=scenarios,coupler_observed_sample_interval=[sample_lo,sample_hi],coupler_examples=coupler,coupler_optimizer_error=err,coupler_random_violation=maxviol,longitudinal_integral_error=long_err,composite_JC=jcs,spin=spin,scope='exact theorems in stated models; numerical checks in float64 except rational tree comparisons; no experimental or continuum certification')
(P/'r11_local_checks.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='scenarios'},indent=2))
