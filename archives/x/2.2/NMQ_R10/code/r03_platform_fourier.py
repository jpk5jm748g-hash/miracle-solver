"""R03: fixed-point matrix certificate for a two-quadrature finite-bandwidth drive.
R02 Hamiltonians, widened R02 bath probability intervals, no device calibration.
All matrix arithmetic checked int64, all error and score endpoints rational.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import factorial, floor, ceil
import numpy as np, json, csv
ROOT=Path(__file__).resolve().parents[1]; D=ROOT/'data'; S=2**28; SCALE=10**12; STEPS=128; h=Q(2,STEPS); N=40
PI=Q(3141592653589793,10**15); pe=Q(3,10**16); piup=Q(22,7)
# Machin's identity and exact alternating enclosures.
def atan(q,k):
 s=sum(((-1)**j*q**(2*j+1)/Q(2*j+1) for j in range(k)),Q(0)); t=s+(-1)**k*q**(2*k+1)/Q(2*k+1);return min(s,t),max(s,t)
a,b=atan(Q(1,5),30);c,d=atan(Q(1,239),12);assert max(abs(16*a-4*d-PI),abs(16*b-4*c-PI))<pe

def trig(j):
 # phase = 2pi*(j+1/2)/STEPS reduced to [-pi,pi]. Taylor error < 1e-24.
 z=Q(2*j+1,STEPS)-(2 if 2*j+1>STEPS else 0); x=z*PI
 c=sum(((-1)**k*x**(2*k)/factorial(2*k) for k in range(23)),Q(0)); s=sum(((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(23)),Q(0))
 assert Q(22,7)**46/factorial(46)<Q(1,10**24)
 return floor(c*S),floor(s*S)
coeff=np.arange(-N//2,N//2+1,dtype=np.int64); aa,bb=np.meshgrid(coeff,coeff,indexing='ij'); ai,bi=aa.ravel(),bb.ravel(); m=len(ai)

def mul(A,B,k=1):
 ar,aj=A;br,bj=B;n=ar.shape[-1]
 for x in (ar,aj,br,bj): assert np.max(np.abs(x))<=2*S
 assert 2*n*(2*S)**2<2**63
 return ((ar@br-aj@bj)//(S*k),(ar@bj+aj@br)//(S*k))

def fixed_step(H,G,uc,eye):
 n=len(H); num=H[None,:,:]*S+uc[:,None,None]*G[None,:,:]; assert np.max(abs(num))<2**62
 aj=(-num)//(100*(STEPS//2)); az=np.zeros_like(aj)
 term=(eye,np.zeros_like(eye)); out=(eye.copy(),np.zeros_like(eye))
 for k in range(1,9):
  term=mul(term,(az,aj),k);out=(out[0]+term[0],out[1]+term[1])
 return out

def normrow(H):return Q(int(np.max(np.sum(abs(H),axis=1))),100)

def err(n,M,B):
 # Exact frozen generator norm <= h M < 1/10. Entry floor + drive trig error <= 4n/S.
 assert h*M<Q(1,10); delta=Q(2*n,S); da=Q(4*n,S); assert h*B*Q(4,S)+delta<=da
 e=Q(0); E=Q(0)
 for k in range(1,9):
  e=((Q(1,10)+da)*e+da*Q(1,10)**(k-1)/factorial(k-1))/k+delta; E+=e
 E+=2*Q(1,10)**9/factorial(9)
 # Outward round all recurrences so denominator size stays bounded.
 up=lambda v:Q(ceil(v*10**15),10**15)
 E=up(E); tot=Q(0)
 for _ in range(STEPS):tot=up((1+E)*tot+E+delta)
 # True mean then midpoint approximation; |u'|<=pi, |u''|<=pi^2.
 timeerr=2*h*h*(M*B*piup/4+B*piup*piup/24)
 # Separate fixed/true midpoint propagator error and unitary time integration error.
 return tot,timeerr,2*tot+tot*tot+timeerr

results={}; rows=[]; lam=Q(1,100)
for name,v in json.loads((D/'r02_summary.json').read_text()).items():
 H=np.array(v['model_H_hundredths'],dtype=np.int64);G=np.array(v['model_G_hundredths'],dtype=np.int64);n=len(H); B=normrow(G);M=normrow(H)+(piup/2+1)*B
 E,Et,Ef=err(n,M,B)
 eye=np.broadcast_to(np.eye(n,dtype=np.int64)*S,(m,n,n)).copy(); U=(eye,np.zeros_like(eye))
 for t in range(STEPS):
  c,s=trig(t);uc=floor(PI*S/2)+(ai*c+bi*s)//N
  U=mul(fixed_step(H,G,uc,eye),U)
 ar,aj=U; f=[]
 for e in [0,1]:
  r=ar[:,2:4,e]+ar[:,0:2,2+e]; im=aj[:,2:4,e]+aj[:,0:2,2+e]
  assert max(np.max(abs(r)),np.max(abs(im)))<=3*S
  f.append(np.sum(r*r+im*im,axis=1));assert np.all(f[-1]>=0)
 # Widen old exact interval using decimal microgrid, independent of float last bit.
 pl=Q(floor(v['best']['lo']*10**6)-1,10**6);ph=Q(ceil(v['best']['hi']*10**6)+1,10**6)
 assert 0<=pl<=Q(35,100)<=ph<=1
 lo=[]; ups=[[],[]]; f_lower=[]
 for j in range(m):
  a,b=Q(int(ai[j]),N),Q(int(bi[j]),N); cost=lam*(a*a+b*b)
  vals=[((1-p)*int(f[0][j])+p*int(f[1][j]))/Q(4*S*S) for p in [pl,ph]]
  fl=max(Q(0),min(vals)-Ef);f_lower.append(fl);ll=floor((fl-cost)*SCALE);uu=[ceil((min(Q(1),x+Ef)-cost)*SCALE) for x in vals]
  lo.append(ll)
  for k in range(2):ups[k].append(uu[k])
  rows.append([name,str(a),str(b),ll,*uu])
 # Smooth endpoint scores each have second coordinate derivative <= 4 (2B)^2+2 lambda.
 # Robust min of both: bound by min of per-endpoint max of the four cell corners.
 C=4*(2*B)**2+2*lam; rem=C/(4*N*N)
 A=np.array(ups,dtype=np.int64).reshape(2,N+1,N+1)
 cell=np.maximum.reduce([A[:,:-1,:-1],A[:,:-1,1:],A[:,1:,:-1],A[:,1:,1:]])
 high=Q(int(np.max(np.min(cell,axis=0))),SCALE)+rem;j=int(np.argmax(lo));low=Q(lo[j],SCALE);assert high>=low
 results[name]=dict(a=float(Q(int(ai[j]),N)),b=float(Q(int(bi[j]),N)),p_lower=str(pl),p_upper=str(ph),fidelity_lower=float(f_lower[j]),score_lower=float(low),score_upper=float(high),score_gap=float(high-low),fixed_U_error=float(E),time_U_error=float(Et),prob_error=float(Ef),grid_interp=float(rem),n_grid=m,time_cells=STEPS)
 print(name,results[name],flush=True)
with (D/'r03_platform_fourier_grid.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['model','a','b','score_lower_scaled','endpoint0_upper_scaled','endpoint1_upper_scaled']);w.writerows(rows)
(D/'r03_platform_fourier_summary.json').write_text(json.dumps(results,indent=2)+'\n')
