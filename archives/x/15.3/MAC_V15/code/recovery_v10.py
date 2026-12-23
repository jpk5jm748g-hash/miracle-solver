"""Local arithmetic verification only. No new external electronic solver or experiment."""
from fractions import Fraction as F
from pathlib import Path
from decimal import Decimal, localcontext, ROUND_FLOOR, ROUND_CEILING
import math,json,random,platform,sys
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_bvp
import scipy
ROOT=Path(__file__).resolve().parents[1]
# C,F,P,R,L; P is vulnerable product, R is recovered.
lo=tuple(map(F,['0.5','0.1','0.4','0.25','0.83','0.25','0.1']))
hi=tuple(map(F,['1','0.05','0.2','0.5','0.14','1','0.01']))
def Q(r):
 d,c,e,a,l,h,z=r
 return [[-d-c-e,e,d,F(0),c],[a,-a-l,F(0),F(0),l],[F(0),F(0),-h-z,h,z],[F(0)]*5,[F(0)]*5]
def rowdot(v,P):return [sum(v[i]*P[i][j] for i in range(5)) for j in range(5)]
def exneg(x):
 m=max(1,math.ceil(x)); y=x/m;s=F(1);w=F(1)
 for j in range(1,66):
  w*=-y/j;s+=w
  if j==64:hi=s
  if j==65:lo=s
 return lo**m,hi**m
def enclose(r,t,N=128):
 q=Q(r);L=max(-q[i][i] for i in range(5));x=L*t
 assert L>0 and x<N+1
 P=[[F(i==j)+q[i][j]/L for j in range(5)] for i in range(5)]
 assert all(sum(row)==1 and min(row)>=0 for row in P)
 v=[F(1),F(0),F(0),F(0),F(0)];w=F(1);s=v[3]
 for n in range(1,N+1):
  v=rowdot(v,P);w*=x/n;s+=w*v[3]
 tail=w*x/(N+1)/(1-x/(N+2));el,eu=exneg(x)
 return el*s,min(F(1),eu*(s+tail))
def dec(x,r):
 with localcontext() as ctx:
  ctx.prec=35;ctx.rounding=r
  return str(Decimal(x.numerator)/Decimal(x.denominator))
def infinity(r):
 d,c,e,a,l,h,z=r;return d/(d+c+e*l/(a+l))*h/(h+z)
rows=[];diff=0.;width=F(0)
for t in map(F,['0.1','1','4','10','20']):
 row={'time_us':float(t)}
 for key,r in [('lower',lo),('upper',hi)]:
  L,U=enclose(r,t);width=max(width,U-L)
  v=expm(float(t)*np.array(Q(r),float))[0,3]
  diff=max(diff,abs(v-float((L+U)/2)))
  row[key]=float((L+U)/2);row[key+'_enclosure']=[dec(L,ROUND_FLOOR),dec(U,ROUND_CEILING)]
 rows.append(row)
assert diff<3e-14
# exact rational pointwise comparison for backward value functions
rng=random.Random(101);dt=F(1,20);vl=[F(0)]*3+[F(1),F(0)];vu=vl.copy();count=0
def step(r,v):
 q=Q(r);assert max(-q[i][i] for i in range(5))*dt<=1
 return [v[i]+dt*sum(q[i][j]*v[j] for j in range(5)) for i in range(5)]
for _ in range(64):
 for v in (vl,vu):assert 0<=v[1]<=v[0]<=v[2]<=1
 lnext=step(lo,vl);unext=step(hi,vu)
 for _ in range(32):
  r=tuple(min(x,y)+abs(x-y)*F(rng.randrange(101),100) for x,y in zip(lo,hi))
  assert all(x<=y for x,y in zip(lnext,step(r,vl)))
  assert all(x<=y for x,y in zip(step(r,vu),unext));count+=1
 vl,vu=lnext,unext
# independent check of reflecting-shell committor and mean contact time.
def mean(r,a,b,D,k):
 return (b**3-a**3)/(3*k*a*a)+(b**3*(1/a-1/r)-(r*r-a*a)/2)/(3*D)
def comm(r,a,b,D,k,lam):
 if lam==0:return np.ones_like(np.asarray(r),dtype=float)
 q=math.sqrt(lam/D)
 def w(r):return np.cosh(q*(b-r))-np.sinh(q*(b-r))/(q*b)
 wp=-q*np.sinh(q*(b-a))+np.cosh(q*(b-a))/b
 ca=k/(k+D*(1/a-wp/w(a)))
 return ca*a*w(r)/(r*w(a))
errors=[];shell=[]
for k in [1.,10.]:
 for lam in [0.,.25,1.]:
  a,b,D=1.,5.,1.;r=np.linspace(a,b,501)
  def rhs(x,y):return np.vstack((y[1],lam/D*y[0]-2*y[1]/x))
  def bc(ya,yb):return [D*ya[1]-k*(ya[0]-1),yb[1]]
  sol=solve_bvp(rhs,bc,r,np.vstack((np.ones_like(r),np.zeros_like(r))),tol=1e-10,max_nodes=25000)
  assert sol.success
  err=float(np.max(abs(sol.sol(r)[0]-comm(r,a,b,D,k,lam))));errors.append(err)
  m=mean(2,a,b,D,k);M=mean(b,a,b,D,k);u=float(comm(2,a,b,D,k,lam))
  assert u+1e-12>=math.exp(-lam*m)
  shell.append(dict(kappa=k,killing=lam,mean_at_2=m,max_mean=M,capture_at_2=u,spin_leakage_example_epsilon=.001,lower=max(0.,u-2*.001**2*M*m)))
assert max(errors)<1e-8
# static isothermal bubble fold, using previous external pure-decane EOS, not actual inception.
rec=json.loads((ROOT/'results/github_eos_v9.json').read_text())['records'][-1];p=rec['properties'];P=101325.;rho=p['D'];sig=p['surface_tension'];pv=p['vapor_pressure'];mu=p['V'];R0=5e-6;pg=P-pv+2*sig/R0
rb=math.sqrt(3*pg*R0**3/(2*sig));pb=pv-4*sig/(3*rb);omega=math.sqrt((3*pg-2*sig/R0)/(rho*R0**2));beta=2*mu/(rho*R0**2)
bubble=dict(R0_um=R0*1e6,fold_R_um=rb*1e6,fold_absolute_pressure_Pa=pb,quasistatic_pressure_drop_Pa=P-pb,small_signal_frequency_Hz=omega/(2*math.pi),viscous_decay_per_s=beta,gas_model='isothermal fixed gas, constant saturation pressure; not dynamic inception')
# NIST gas-phase kinetic records: dose budget only (not a solution rate).
kin=[]
for delta in [1e-2,1e-3,1e-4,1e-6]:
 kin.append(dict(max_loss=delta,dimensionless_dose=-math.log1p(-delta),exposure_at_k_upper_cm3_molecule_s= -math.log1p(-delta)/2.99e-11))
res=dict(rate_box={'lower':list(map(str,lo)),'upper':list(map(str,hi))},finite_time=rows,asymptotic={'lower_fraction':str(infinity(lo)),'upper_fraction':str(infinity(hi)),'lower':float(infinity(lo)),'upper':float(infinity(hi))},max_internal_interval_width=float(width),expm_difference=diff,exact_discrete_comparisons=count,reflecting_shell=shell,reflecting_bvp_max_difference=max(errors),bubble=bubble,gas_OH_dose_budget=kin,environment=dict(python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__))
(ROOT/'results/recovery_v10.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
