#!/usr/bin/env python3
"""Exact integer-polynomial a posteriori certificate for the isolated compact bridge.
No numerical linear algebra is used for verification. Candidate coefficients are quantized,
then integer Chebyshev operations include every outward single hop on the charge lattice.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from fractions import Fraction as F
from math import isqrt,lcm
from pathlib import Path
import numpy as np,json
def labels(n,m,p,q):
 return [(j,a,b) for j in range(-m,m+1) for a in range(j%2,2*n+1,2) if a or p==1 for b in range(j%2,2*n+1,2) if b or q==1]
P=Path(__file__).resolve().parent
# Rational enclosure used in preceding R08 work; e.g. verified by alternating Machin series.
# Verify pi independently using arctan(1/5), arctan(1/239).
def atan_interval(q,N):
 a=sum((F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(N)),F(0));b=a+F((-1)**N,(2*N+1)*q**(2*N+1));return min(a,b),max(a,b)
a,b=atan_interval(5,40),atan_interval(239,15);lo=16*a[0]-4*b[1];hi=16*a[1]-4*b[0]
pi=F('3.14159265358979323846264338327950288');dp=max(abs(lo-pi),abs(hi-pi));assert dp<F('1e-35')
EC=F('.22311025');EJ=F('15.34756270');c=F('.8292431492647234');D=100;T=80;Vden=10**15;Bden=10**14;Eden=10**14

def qint(x,den):return np.rint(x*den).astype(np.int64).astype(object)
def prod(a,b): # return integer coefficients of 2*A*B (first factor scalar)
 out=np.zeros((len(a)+len(b)-1,)+b.shape[1:],object)
 for i,x in enumerate(a):
  if x==0:continue
  for j,y in enumerate(b):
   out[i+j]+=x*y;out[abs(i-j)]+=x*y
 return out

def comb(terms):
 den=lcm(*(d for a,d in terms));out=np.zeros((max(len(a) for a,d in terms),)+terms[0][0].shape[1:],object)
 for a,d in terms:out[:len(a)]+=a*(den//d)
 return out,den

def deriv(a):
 out=np.zeros_like(a)
 for k in range(1,len(a)):
  for j in range(k-1,-1,-2):out[j]+=a[k]*(k if j==0 else 2*k)
 return out

def integral(a,den):return sum((F(int(z),den)*F(T,1-i*i) for i,z in enumerate(a) if i%2==0),F(0))
def sqrtup(x,scale=10**18):
 assert x>=0;n=(x.numerator*scale**2+x.denominator-1)//x.denominator;k=isqrt(n);return F(k+(k*k<n),scale)
def wnorm2(x,w):return int(np.sum(x*x*w))
def normv(x,y,den,w):return sqrtup(F(wnorm2(x,w)+wnorm2(y,w),den**2))
def integrated_norm(x,y,den,w):
 # Cauchy-Schwarz + Chebyshev orthogonality: integral_0^T norm <= T*pi/4 sqrt(S), S=2||r0||²+sum ||rk||².
 S=2*(wnorm2(x[0],w)+wnorm2(y[0],w))+wnorm2(x[1:],w)+wnorm2(y[1:],w)
 # T*pi/4 * sqrt(S) (since int sqrt weight² = pi/2, norm integral weighted = pi*S/2).
 return F(T,4)*hi*sqrtup(F(S,den**2))
# Exact representative-coordinate Hamiltonian maps, with multiplicity-weighted norm.
def operator(n,m,p,q):
 src=labels(n,m,p,q);ext=labels(n+1,m+1,p,q);ind={k:i for i,k in enumerate(src)};eid={k:i for i,k in enumerate(ext)};take=np.array([eid[k] for k in src]);w=np.array([(1 if a==0 else 2)*(1 if b==0 else 2) for _,a,b in ext],object)
 def hop(kind):
  out=[]
  for i,(j,a,b) in enumerate(ext):
   near=[(j,a+2,b),(j,a-2,b),(j,a,b+2),(j,a,b-2)] if kind=='cos' else [(j+s,a+u,b+v) for s in [-1,1] for u in [-1,1] for v in [-1,1]]
   for jj,aa,bb in near:
    k=(jj,abs(aa),abs(bb));z=ind.get(k)
    if z is not None:out.append((i,z,(p if aa<0 else 1)*(q if bb<0 else 1)))
  return out
 cos=hop('cos');br=hop('bridge');hden=lcm(EC.denominator,EJ.denominator*2);diag=np.array([int((EC*(a*a+b*b)+D*j*j)*hden) for j,a,b in src],object)
 def maps(v):
  C=np.zeros((len(v),len(ext)),object);W=C.copy();H=C.copy();H[:,take]=v*diag
  for i,z,s in cos:C[:,i]+=s*v[:,z]
  for i,z,s in br:W[:,i]+=s*v[:,z]
  H-=int(EJ*hden/2)*C
  E=np.zeros_like(C);E[:,take]=v
  return H,C,W,E
 return maps,hden,w,take
# Actual polynomial bridge amplitude b(x) = (1-x²)^2 p(x), not the floating sine candidate.
f=np.load(P/'r09_rational_1_1.npz');b=prod(f['bf'].astype(object),np.array([3,0,-4,0,1],object));bd=16*Bden
# check common pulse max by rational grid and Lipschitz |T_k'|<=k².
def eval_poly(a,den,x):
 y=z=F(0)
 for v in a[:0:-1]:y,z=2*x*y-z+F(int(v),den),y
 return x*y-z+F(int(a[0]),den)
assert eval_poly(b,bd,F(-1))==eval_poly(b,bd,F(1))==0
lip=sum(F(abs(int(v))*k*k,bd) for k,v in enumerate(b));grid=1000
maxb=max(abs(eval_poly(b,bd,F(j,grid))) for j in range(-grid,grid+1))+lip/(2*grid)
assert 2*maxb**2/D<F('.45')
# Local junction correction (1+c)b²/D times the unhalved cosine-hop operator.
b2=prod(b,b);b2d=2*bd**2;local_num=(1+c).numerator;local_den=(1+c).denominator*D
r04=json.load(open(P/'r04_gate.json'));bare=[F(str(z['energy_GHz'])) for z in r04['spectral']];records=[];phases=[]
for p,q in [(1,1),(1,-1),(-1,-1)]:
 f=np.load(P/f'r09_rational_{p}_{q}.npz');n,m=int(f['n']),int(f['m']);maps,hd,w,take=operator(n,m,p,q);r=f['r'].astype(object);im=f['i'].astype(object);ef=f['ef'].astype(object);phase=integral(ef,Eden);phases.append(phase)
 # (H-E)v, exact rational coefficients in GHz.
 def calc(v):
  H,C,W,E=maps(v)
  K,kd=comb([(H,hd*Vden),(prod(b2,C)*local_num,2*b2d*local_den*Vden),(-prod(b,W),4*bd*Vden),(-prod(ef,E),2*Eden*Vden)])
  return K,kd,E,H
 kr,dr,er,hr=calc(r);ki,di,ei,hi0=calc(im);assert dr==di
 # residual i dv/dt - 2*pi*(H-E)v, approximate pi enclosed above.
 rr,rd=comb([(-deriv(ei),40*Vden),(-kr*(2*pi.numerator),dr*pi.denominator)])
 ri,rid=comb([(deriv(er),40*Vden),(-ki*(2*pi.numerator),di*pi.denominator)]);assert rd==rid
 residual=integrated_norm(rr,ri,rd,w)+2*dp*integrated_norm(kr,ki,dr,w)
 v0r=(er*np.array([(-1)**i for i in range(len(er))],object)[:,None]).sum(axis=0);v0i=(ei*np.array([(-1)**i for i in range(len(ei))],object)[:,None]).sum(axis=0);v1r=er.sum(axis=0);v1i=ei.sum(axis=0)
 norm0=F(wnorm2(v0r,w)+wnorm2(v0i,w),Vden**2);eg=bare[p==-1]+bare[q==-1]
 # H0 at endpoints, certify ground proximity using inherited parity gap >9.2 GHz and energy enclosure ±3e-10 GHz.
 h0r=(hr*np.array([(-1)**i for i in range(len(hr))],object)[:,None]).sum(axis=0);h0i=(hi0*np.array([(-1)**i for i in range(len(hi0))],object)[:,None]).sum(axis=0)
 den=lcm(hd,eg.denominator);gr=h0r*(den//hd)-v0r*eg.numerator*(den//eg.denominator);gi=h0i*(den//hd)-v0i*eg.numerator*(den//eg.denominator)
 initial_res=normv(gr,gi,den*Vden,w)+F('3e-10')*sqrtup(norm0)
 initial=abs(norm0-1)+2*initial_res/9 # sign/phase chosen by positive overlap; gap to all excited >9 GHz
 endpoint_diff=normv(v1r-v0r,v1i-v0i,Vden,w)
 total=2*initial+endpoint_diff+residual
 rec=dict(parity=[p,q],dimension=len(take),embedded_dimension=len(w),integrated_residual_bound=float(residual),initial_state_bound=float(initial),endpoint_difference_bound=float(endpoint_diff),sector_isometry_bound=float(total),integrated_energy_exact=str(phase),residual_bound_exact=str(residual),sector_bound_exact=str(total));records.append(rec);print(rec,flush=True)
# Conditional phase of exp(-i 2pi integral E); -pi and +pi are equivalent. Equal mixed sectors by swap.
cond=phases[0]-2*phases[1]+phases[2];phase_err=2*hi*abs(cond+F(1,2));gate=max(F(r['sector_bound_exact']) for r in records)+phase_err/4
assert gate<F('2.2e-5')
res=dict(scope='Exact rational certificate for isolated ideal four-island Hamiltonian, polynomial pulse and local phase corrections. No spectators, dissipation, or fabrication.',max_bridge_GHz_bound=float(maxb),max_lambda_GHz_bound=float(2*maxb**2/D),conditional_phase_error_bound_rad=float(phase_err),gate_isometry_bound=float(gate),gate_isometry_bound_exact=str(gate),sectors=records)
(P/'r09_exact_gate.json').write_text(json.dumps(res,indent=2));print(res,flush=True)
