#!/usr/bin/env python3
"""Deterministic R02 benchmarks. Exact Hermite moments and rational root brackets;
all quadrature, time integration, and plotted values are floating point."""
from pathlib import Path
import itertools,json,math
from fractions import Fraction as F
import numpy as np
from scipy.special import roots_hermitenorm,jv
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1]; O=R/'results'; FIG=R/'figures'; J={}
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
def an(n):return sum(F(math.comb(n,2*k)*math.comb(2*k,k),3**n) for k in range(n//2+1))
assert an(1)==an(2)==F(1,3) and an(3)==F(7,27) and an(4)==F(19,81)
J['maxwell']={'a_1_to_12':[str(an(n)) for n in range(1,13)],'eigenvalues_1_to_12':[str(3-9*an(n)) for n in range(1,13)],'exact_gap':'2/3'}
perms=list(itertools.permutations(range(3)));basis=np.array([[1/np.sqrt(2),1/np.sqrt(6)],[-1/np.sqrt(2),1/np.sqrt(6)],[0,-2/np.sqrt(6)]])
sigma=.30;beta=1.
def loss(p0,n=16,angles=384):
 x,w=roots_hermitenorm(n);w=w/np.sqrt(2*np.pi);X,Y=np.meshgrid(x,x,indexing='ij');p=np.column_stack([np.full(n*n,p0),X.ravel(),Y.ravel()]);w2=(w[:,None]*w[None,:]).ravel();c=p.mean(axis=1);z=p@basis;th=2*np.pi*np.arange(angles)/angles;ct=np.cos(th)[None,:];st=np.sin(th)[None,:];zt=np.stack([z[:,0,None]*ct-z[:,1,None]*st,z[:,0,None]*st+z[:,1,None]*ct],axis=-1);q=c[:,None,None]+zt@basis.T;a=np.zeros(q.shape[:2])
 for perm in perms:
  d=(q[:,:,perm]-p[:,None,:])**2;a+=np.sum(np.exp(-.5*sigma**2*(d.sum(axis=2,keepdims=True)-d)),axis=2)
 b=(a/18)**2;assert np.max(b)<=1+1e-12 and np.min(b)>=0
 return float(w2@b.mean(axis=1))
pgrid=np.array([0,1,2,4,8,16,32,64],float);rates=np.array([loss(p) for p in pgrid]);refined=np.array([loss(p,24,768) for p in pgrid]);assert rates[-1]<rates[0]/10 and np.max(abs(refined-rates))<1e-3
J['born_loss']={'sigma':sigma,'beta':beta,'p':pgrid.tolist(),'rates':refined.tolist(),'max_refinement_difference':float(np.max(abs(refined-rates))),'scope':'normalized symmetrized free Born; classical Maxwell partner law'}
np.savetxt(O/'born_loss.csv',np.column_stack([pgrid,rates,refined]),delimiter=',',header='momentum,coarse,fine',comments='')
fig,ax=plt.subplots(figsize=(5.9,2.8));ax.semilogy(pgrid,refined,'o-');ax.set(xlabel='Tagged momentum',ylabel='Normalized collision frequency');fig.tight_layout();fig.savefig(FIG/'r02_loss.pdf');plt.close(fig)
# Exact rational brackets using alternating arctangent series and Machin formula.
def atan_small(x):
 assert abs(x)<=F(1,2)
 if x<0:
  a,b=atan_small(-x);return -b,-a
 s=sum(((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(40)),F(0));return s,s+x**81/F(81)
a,b=atan_small(F(1,5));c,d=atan_small(F(1,239));PI=(16*a-4*d,16*b-4*c)
def atan(x):
 if x>1:
  a,b=atan(1/x);return PI[0]/2-b,PI[1]/2-a
 if x>F(1,2):
  a,b=atan_small((x-1)/(1+x));return PI[0]/4+a,PI[1]/4+b
 return atan_small(x)
def fb(x,m):
 a,b=atan(x);c,d=atan(2*x);p,q=sorted([2*(x-m)*PI[0],2*(x-m)*PI[1]]);return p+2*a+2*c,q+2*b+2*d
def bracket(m):
 lo,hi=F(0),F(m+1)
 for _ in range(45):
  mid=(lo+hi)/2;a,b=fb(mid,m)
  if a>0:hi=mid
  elif b<0:lo=mid
  else:raise AssertionError('unresolved sign')
 assert fb(lo,m)[1]<0 and fb(hi,m)[0]>0
 return lo,hi
br=[bracket(m) for m in (1,2)];ks=[float((a+b)/2) for a,b in br];L=2*np.pi;sig=.6
def coeff(k):
 out=[]
 for perm in perms:
  a=1+0j
  for j in range(3):
   for l in range(j+1,3):
    if perm[j]>perm[l]:
     u=k[perm[l]]-k[perm[j]];a*=(u-1j)/(u+1j)
  out.append(a)
 return np.array(out)
def integrals(panels,n):
 x,w=leggauss(n);u=((np.arange(panels)[:,None]+(x+1)/2)/panels).ravel();w=np.tile(w/(2*panels),panels);U,V=np.meshgrid(u,u,indexing='ij');a=L*U;b=L*(1-U)*V;W=6*L**3*(1-U)**2*(1-V)*w[:,None]*w[None,:]
 def wave(kval):
  k=np.array([-kval,0,kval]);res=np.zeros(a.shape,complex)
  for perm,C in zip(perms,coeff(k)):res+=C*np.exp(1j*((k[perm[1]]+k[perm[2]])*a+k[perm[2]]*b))
  return res
 def g(z):return sum(np.exp(-.5*((z+j*L)/sig)**2) for j in range(-4,5))
 ga,gb,gab=g(a),g(b),g(a+b);pot=ga*gab+ga*gb+gab*gb;A,B=map(wave,ks);norm1=np.sum(W*abs(A)**2);norm2=np.sum(W*abs(B)**2);overlap=np.sum(W*A.conj()*B);num=np.sum(W*B.conj()*pot*A);return np.array([norm1,norm2,overlap,num,num/np.sqrt(norm1*norm2)],complex)
coarse=integrals(8,12);fine=integrals(16,16);assert abs(fine[2])<1e-8 and abs(fine[4])>1e-4 and np.max(abs(fine-coarse))<1e-6
R0=1/8;K=2.;Mbound=6*L**3*(1+R0)**3*36*np.exp(4*K*L*R0)*27*np.exp((2*L*R0)**2/sig**2);rho=1/(2*16*R0);quaderr=4*Mbound*rho**32/(1-rho)
J['bethe_form_factor']={'L':'2*pi','c':1,'sigma':sig,'k_brackets_rational':[[str(a),str(b)] for a,b in br],'k_midpoints':ks,'norms':[float(fine[0].real),float(fine[1].real)],'overlap_abs':float(abs(fine[2])),'normalized_matrix_element_real_imag':[float(fine[4].real),float(fine[4].imag)],'matrix_element_abs':float(abs(fine[4])),'max_quadrature_refinement_difference':float(np.max(abs(fine-coarse))),'analytic_quadrature_bound_unnormalized':float(quaderr),'note':'root brackets exact; analytic quadrature bound in exact arithmetic evaluated in floating point; rounding not interval certified'}
# Free local gaussification benchmark: occupations n_i=b_i b_{i+1}.
prob=.5;tt=np.array([0,1,2,4,8,16,32,64,128],float)
def gc(t,extra):
 m=np.arange(-int(2*t+extra),int(2*t+extra)+1);u=lambda x,y:(1j)**(x-y)*jv(x-y,2*t);d=u(0,m)*u(1,m+1)-u(0,m+1)*u(1,m);return prob**3*(1-prob)*np.sum(abs(d)**2)
gc1=np.array([gc(t,80) for t in tt]);gc2=np.array([gc(t,120) for t in tt]);assert abs(gc2[0]-.0625)<1e-14 and gc2[-1]<gc2[0]/20 and np.max(abs(gc1-gc2))<1e-12
J['free_gge']={'time':tt.tolist(),'connected_density_correlation':gc2.tolist(),'max_refinement_error':float(np.max(abs(gc1-gc2))),'occupation':prob**2,'target_density_correlation':0.0}
np.savetxt(O/'free_gge.csv',np.column_stack([tt,gc2]),delimiter=',',header='time,connected_density_correlation',comments='')
# Nonlinear finite-velocity relaxation, smooth discrete Euler comparison.
M=5;v=np.arange(-M,M+1);psi=np.array([v**0,v,v*v],float);aa=[];bb=[]
for j in range(-M+2,M-1):aa.append([j-2,j+1,j+1]);bb.append([j-1,j-1,j+2])
aa.append([-2,0,0,0]);bb.append([-1,-1,-1,1]);count=lambda a:np.array([np.bincount(np.array(q)+M,minlength=len(v)) for q in a]).T;A=count(aa);B=count(bb);S=B-A;assert np.max(abs(psi@S))==0
T=.35
def run(nx,epslist,dtfactor):
 x=2*np.pi*np.arange(nx)/nx;k=np.fft.fftfreq(nx,1/nx);k[nx//2]=0;D=lambda y:np.fft.ifft(1j*k*np.fft.fft(y,axis=-1),axis=-1).real;theta0=np.array([.05*np.cos(x),.01*np.sin(x),-.09+0*x]);g0=np.exp(psi.T@theta0)
 def macro(th):
  g=np.exp(psi.T@th);J=np.einsum('ai,ix,bi->xab',psi,g,psi);return np.linalg.solve(J,(-D(psi@(v[:,None]*g))).T[...,None])[...,0].T
 def kin(f,eps):return -v[:,None]*D(f)+S@(np.exp(A.T@np.log(f))-np.exp(B.T@np.log(f)))/eps
 def rk(fun,y,h):
  k1=fun(y);k2=fun(y+h*k1/2);k3=fun(y+h*k2/2);k4=fun(y+h*k3);return y+h*(k1+2*k2+2*k3+k4)/6
 def integ(fun,y,step):
  n=int(np.ceil(T/step));h=T/n
  for _ in range(n):y=rk(fun,y,h)
  return y
 th=integ(macro,theta0,.001*dtfactor);g=np.exp(psi.T@th);out=[];init=np.mean(psi@g0,axis=1)
 for eps in epslist:
  f=integ(lambda f:kin(f,eps),g0.copy(),min(.001,eps/30)*dtfactor);assert np.min(f)>0
  h=np.mean(np.sum(f*np.log(f/g)-f+g,axis=0));err=np.linalg.norm(psi@(f-g))/np.linalg.norm(psi@g);cons=np.max(abs(np.mean(psi@f,axis=1)-init));assert cons<1e-10
  out.append([eps,h,err,cons,float(f.min())])
 return out
elist=[.1,.05,.025,.0125];rows=np.array(run(64,elist,1.));fine2=np.array(run(96,elist,.5));assert np.all(np.diff(fine2[:,1])<0) and np.max(abs(rows[:,1]-fine2[:,1]))<1e-7
J['nonlinear_euler']={'time':T,'epsilon':elist,'columns':['epsilon','relative_entropy','relative_moment_error','global_conservation_error','min_population'],'coarse':rows.tolist(),'fine':fine2.tolist(),'max_entropy_refinement_difference':float(np.max(abs(rows[:,1]-fine2[:,1]))),'last_entropy_ratio':float(fine2[-2,1]/fine2[-1,1])}
np.savetxt(O/'nonlinear_euler.csv',fine2,delimiter=',',header=','.join(J['nonlinear_euler']['columns']),comments='')
fig,ax=plt.subplots(figsize=(5.9,2.8));ax.loglog(fine2[:,0],fine2[:,1],'o-',label='Relative entropy');ax.loglog(fine2[:,0],fine2[-1,1]*(fine2[:,0]/fine2[-1,0])**2,'--',label='Quadratic reference');ax.set(xlabel='Relaxation parameter',ylabel='Relative entropy at t=0.35');ax.legend();fig.tight_layout();fig.savefig(FIG/'r02_nonlinear.pdf');plt.close(fig)
(O/'verification_r02.json').write_text(json.dumps(J,indent=2)+'\n');print(json.dumps(J,indent=2));print('ALL R02 ASSERTIONS PASSED')
