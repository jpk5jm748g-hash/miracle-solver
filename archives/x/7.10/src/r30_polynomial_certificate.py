"""Exact-domain polynomial primal/dual certificate. Floating solver proposes coefficients; all accepted bounds are rational."""
import math,json,itertools,sys
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from pathlib import Path
Z={}; one={(0,0,0):F(1)}
def add(a,b):
 c=a.copy()
 for k,v in b.items(): c[k]=c.get(k,F(0))+v
 return {k:v for k,v in c.items() if v}
def sc(a,s): return {k:v*s for k,v in a.items() if v*s}
def mul(a,b):
 c={}
 for k,v in a.items():
  for l,w in b.items():
   t=tuple(x+y for x,y in zip(k,l));c[t]=c.get(t,F(0))+v*w
 return {k:v for k,v in c.items() if v}
def der(a,i):
 c={}
 for k,v in a.items():
  if k[i]:
   l=list(k);l[i]-=1;c[tuple(l)]=v*k[i]*[F(1,2),F(2),F(1,2)][i]
 return c
def mon(k): return {tuple(k):F(1)}
def mons(d):return [k for k in itertools.product(range(d+1),repeat=3) if sum(k)<=d]
def atan_interval(x,n):
 s=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)),F(0));t=s+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(s,t),max(s,t)
a,b=atan_interval(F(1,5),32);c,d=atan_interval(F(1,239),12)
pl=F('3.141592653589793238462643383279');ph=F('3.141592653589793238462643383280')
assert pl<16*a-4*d<16*b-4*c<ph
Plo,Phi=pl**2,ph**2;Pmid=(Plo+Phi)/2
alpha=F(3,28);vol=F(1,128);L=alpha/vol;dl=2*alpha/Phi
regions=[((F(15,16),F(17,16)),(F(-1,4),F(1,4)),z) for z in [(F(-3,16),F(-1,8)),(F(-1,8),F(1,8)),(F(1,8),F(3,16))]]
fac=math.factorial
@lru_cache(None)
def moment(k,reg):
 i,j,h=k
 if reg>=0:return 2*math.prod((r**(n+1)-l**(n+1))/F(n+1) for n,(l,r) in zip(k,regions[reg]))
 if i%2 or j%2 or h%2:return F(0)
 m,n,t=i//2,h//2,j//2
 angular=F(2*fac(2*m)*fac(2*n),4**(m+n)*fac(m)*fac(n)*fac(m+n))
 s=F(0)
 for r in range(0,i+h+2,2):
  p=r//2
  disk=F(fac(2*p)*fac(2*t),4**(p+t)*fac(p)*fac(t)*fac(p+t+1))*F(1,2)**(2*(p+t)+2)
  s+=math.comb(i+h+1,r)*2**(i+h+1-r)*disk
 return angular*s*F(2)**(j-i-h)
@lru_cache(None)
def ip0(a,b,reg):return sum((v*w*moment(tuple(x+y for x,y in zip(k,l)),reg) for k,v in a for l,w in b),F(0))
def ip(a,b,r):return ip0(tuple(sorted(a.items())),tuple(sorted(b.items())),r)
def inn(a,b):
 base=ip(a[0],b[0],-1)
 const=sum((ip(add(a[0],a[t+1]),add(b[0],b[t+1]),t)-ip(a[0],b[0],t) for t in range(3)),F(0))
 return base,const
def pp(a):return (a,Z,Z,Z)
def aa(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def ss(a,s):return tuple(sc(x,s) for x in a)
def dd(a,i):return tuple(der(x,i) for x in a)
def sumf(fs):
 c=pp(Z)
 for f in fs:c=aa(c,f)
 return c
def pairadd(a,b):return a[0]+b[0],a[1]+b[1]
def pairsc(a,s):return a[0]*s,a[1]*s
def pairtotal(seq):
 a,b=F(0),F(0)
 for x,y in seq:a+=x;b+=y
 return a,b
def ev(pair,P=Pmid):return pair[0]*P+pair[1]
def low(pair):return min(ev(pair,Plo),ev(pair,Phi))
def high(pair):return max(ev(pair,Plo),ev(pair,Phi))
def dot(a,b):return pairtotal(inn(x,y) for x,y in zip(a,b))
def boxinner(a,b):return sum((ip(add(a[0],a[t+1]),add(b[0],b[t+1]),t) for t in (0,2)),F(0))
comps=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)];weights=[1,1,1,2,2,2]
def strain(u):return [ss(aa(dd(u[i],j),dd(u[j],i)),F(1,2)) for i,j in comps]
def tr(t):return sumf(t[:3])
def symip(a,b):return pairtotal(pairsc(inn(x,y),w) for x,y,w in zip(a,b,weights))
def div(t):return [sumf(dd(t[comps.index(tuple(sorted((i,j))))],j) for j in range(3)) for i in range(3)]
def qpair(e,e2):return pairadd(pairsc(symip(e,e2),2),inn(tr(e),tr(e2)))
def primal_pair(u,v,e,e2):
 m=dot(u,v);assert m[1]==0
 return pairadd(qpair(e,e2),(F(0),2*alpha*m[0]+L*boxinner(u[2],v[2])))
def stress_pair(t,s):return pairadd(pairsc(symip(t,s),F(1,2)),pairsc(inn(tr(t),tr(s)),F(-1,10)))
def wp(a,b):return pairadd(pairsc(dot(a,b),1/dl),(F(0),(1/(dl+L)-1/dl)*boxinner(a[2],b[2])))
def combo(basis,coeff):return [sumf(ss(b[j],c) for b,c in zip(basis,coeff) if c) for j in range(len(basis[0]))]
def roundsolve(K,b):
 k=np.array(K,float);bb=np.array(b,float);diag=np.sqrt(np.diag(k));kh=k/diag[:,None]/diag[None,:]
 v=np.linalg.lstsq(kh,bb/diag,rcond=1e-12)[0]/diag
 return [F(round(float(x)*10**10),10**10) for x in v]
r2=add(sc(mon((2,0,0)),4),sc(mon((0,0,2)),4));s=add(add(r2,sc(mon((0,2,0)),F(1,4))),sc(one,F(15,4)))
boundary=sc(add(mul(s,s),sc(r2,-16)),F(-1,16))
def solve(parity,pdeg,tdeg,stored=None):
 g=[pp(Z),pp(Z),(Z,sc(one,L*(-1 if parity else 1)),Z,sc(one,L))];ub=[]
 for i in range(3):
  for k in mons(pdeg):
   if k[1]%2!=(i==1) or k[2]%2!=(parity^(i!=2)):continue
   u=[pp(Z)]*3;u[i]=pp(mon(k));ub.append(u)
 eb=list(map(strain,ub));nb=len(ub)
 if stored:uc=list(map(F,stored['primal_coeffs']))
 else:
  K=[[F(0)]*nb for _ in ub]
  for i in range(nb):
   for j in range(i+1):K[i][j]=K[j][i]=ev(primal_pair(ub[i],ub[j],eb[i],eb[j]))
  uc=roundsolve(K,[ev(dot(g,u)) for u in ub])
 u=combo(ub,uc);J=pairadd(pairsc(dot(g,u),2),pairsc(primal_pair(u,u,strain(u),strain(u)),-1));lb=low(J)/2;tb=[]
 for c,(i,j) in enumerate(comps):
  for k in mons(tdeg):
   if k[1]%2!=((i==1)^(j==1)) or k[2]%2!=(parity^1^(i==2)^(j==2)):continue
   t=[pp(Z)]*6;t[c]=pp(mul(boundary,mon(k)));tb.append(t)
 # Exact zero-traction tangential stresses along toroidal rotations.
 tvec=[sc(mon((0,0,1)),-2),Z,sc(mon((1,0,0)),2)]
 for k in mons(tdeg):
  if k[1]%2 or k[2]%2!=(parity^1):continue
  tb.append([pp(mul(mul(tvec[i],tvec[j]),mon(k))) for i,j in comps])
 # Piecewise prism stresses. A continuous scalar with zero outer end values,
 # only zz component; no lateral traction even with x,y variation.
 for k in mons(3):
  if k[1]%2 or k[2]%2!=(parity^1):continue
  scalar=mul(mon(k),add(sc(one,F(9,256)),sc(mon((0,0,2)),-1)))
  t=[pp(Z)]*6;t[2]=(Z,scalar,scalar,scalar);tb.append(t)
 if parity:
  t=[pp(Z)]*6
  t[2]=(Z,sc(add(sc(mon((0,0,1)),2),sc(one,F(3,8))),L),sc(one,L/8),sc(add(sc(one,F(3,8)),sc(mon((0,0,1)),-2)),L));tb.append(t)
 db=list(map(div,tb));nt=len(tb)
 if stored:tc=list(map(F,stored['stress_coeffs']))
 else:
  D=[[F(0)]*nt for _ in tb]
  for i in range(nt):
   for j in range(i+1):D[i][j]=D[j][i]=ev(pairadd(stress_pair(tb[i],tb[j]),wp(db[i],db[j])))
  tc=roundsolve(D,[-ev(wp(g,d)) for d in db])
 tau=combo(tb,tc);rem=[aa(x,y) for x,y in zip(g,div(tau))];U=pairadd(stress_pair(tau,tau),wp(rem,rem));upper=high(U)/2
 assert len(uc)==nb and len(tc)==nt and upper>=lb>0
 print('parity',parity,'primal',nb,'stress',nt,'bounds',float(lb),float(upper),flush=True)
 return {'parity':parity,'primal_degree':pdeg,'stress_degree':tdeg,'primal_dim':nb,'stress_dim':nt,'lower_exact':str(lb),'upper_exact':str(upper),'lower':float(lb),'upper':float(upper),'primal_coeffs':[str(x) for x in uc],'stress_coeffs':[str(x) for x in tc]}
if __name__=='__main__':
 assert moment((0,0,0),-1)==1 and moment((0,0,0),0)==vol
 pdeg=int(sys.argv[1]) if len(sys.argv)>1 else 5;tdeg=int(sys.argv[2]) if len(sys.argv)>2 else 3
 dest=Path(sys.argv[3]) if len(sys.argv)>3 else Path('results/r30_polynomial_certificate.json')
 stored=json.loads(dest.read_text())['rows'] if len(sys.argv)>4 and sys.argv[4]=='verify' else [None,None]
 rows=[solve(p,pdeg,tdeg,stored[p]) for p in [0,1]]
 lp,up,lm,um=[F(rows[i][s]) for i,s in [(0,'lower_exact'),(0,'upper_exact'),(1,'lower_exact'),(1,'upper_exact')]]
 # Independently known primal and dual bounds may be intersected.
 lp=max(lp,alpha*F(1573,2378));up=min(up,alpha);um=min(um,alpha/4)
 out={'scope':'Exact rational postprocessing of polynomial trial fields on smooth R28 embedded torus; no measured material.','rows':rows,'s_interval':[str((lp+lm)/2),str((up+um)/2)],'gamma_interval':[str((lp-um)/2),str((up-lm)/2)]}
 if stored[0]:
  assert all(r['lower_exact']==s['lower_exact'] and r['upper_exact']==s['upper_exact'] for r,s in zip(rows,stored));print('STORED RATIONAL CERTIFICATE PASS')
 else:dest.write_text(json.dumps(out,indent=2)+'\n')
 print('s',list(map(lambda x:float(F(x)),out['s_interval'])),'gamma',list(map(lambda x:float(F(x)),out['gamma_interval'])))
