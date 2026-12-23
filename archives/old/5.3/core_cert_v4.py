"""Rational Bernstein certificate of the radial GP core. SciPy only generates candidates."""
from fractions import Fraction as F
from math import comb
import json,sys,pathlib
P=pathlib.Path(__file__).resolve().parent

def add(*ps):
 r=[F(0)]*max(map(len,ps))
 for p in ps:
  for i,x in enumerate(p):r[i]+=x
 return r

def scale(p,a):return [a*x for x in p]
def mul(p,q):
 r=[F(0)]*(len(p)+len(q)-1)
 for i,a in enumerate(p):
  for j,b in enumerate(q):r[i+j]+=a*b
 return r

def der(p):return [i*p[i] for i in range(1,len(p))] or [F(0)]
def bern(p):
 n=len(p)-1
 return [sum(p[j]*F(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def piece(l,r,yl,yr):
 d=r-l;a,b,c=yl;A,B,C=yr
 p0=a;p1=d*b;p2=d*d*c/2
 u=A-p0-p1-p2;v=d*B-p1-2*p2;w=d*d*C-2*p2
 return [p0,p1,p2,10*u-4*v+w/2,-15*u+7*v-w,6*u-3*v+w/2]

def verify(cert):
 R=F(cert['R']);ss=list(map(F,cert['nodes']));ys=[list(map(F,y)) for y in cert['jets']]
 assert len(ss)==len(ys) and ss[0]==0 and ss[-1]==R*R and ys[-1][0]==1/R
 assert ys[0][1]==-ys[0][0]/8
 eps=F(0);hmin=None;maxp2=F(0)
 for i in range(len(ss)-1):
  l,r=ss[i:i+2];d=r-l;assert d>0
  p=piece(l,r,ys[i],ys[i+1]);m=min(bern(p));assert m>0
  hmin=m if hmin is None else min(hmin,m)
  p3=mul(mul(p,p),p);s=[l,d]
  res=add(scale(mul(s,der(der(p))),4/d**2),scale(der(p),8/d),p,scale(mul(s,p3),-1))
  if i==0:
   assert res[0]==0;b=bern(res[1:]);lower=d*m**3
  else:b=bern(res);lower=l*m**3
  eps=max(eps,max(map(abs,b))/lower)
  maxp2=max(maxp2,max(bern(mul(s,mul(p,p)))))
 def up(x):return F(-(-x.numerator*10**12//x.denominator),10**12)
 eps=up(eps);p2=up(maxp2);assert eps<1
 return {'R':int(R),'pieces':len(ss)-1,'epsilon':str(eps),'p_squared_upper':str(p2),'f_squared_sup_error':str(up(eps*p2)),'epsilon_decimal':float(eps),'f_squared_sup_error_decimal':float(up(eps*p2))}

def generate(R,step):
 import numpy as np
 from scipy.integrate import solve_bvp
 xs=np.geomspace(1e-5,R,1200)
 def fun(x,y):return np.vstack((y[1],-3*y[1]/x-(1-x*x*y[0]**2)*y[0]))
 def bc(a,b):return np.array([a[1]+xs[0]*a[0]/4,b[0]-1/R])
 guess=1/np.sqrt(xs*xs+3)
 sol=solve_bvp(fun,bc,xs,np.vstack((guess,-xs*guess**3)),tol=1e-9,max_nodes=40000)
 if not sol.success:raise RuntimeError(sol.message)
 nodes=[F(0)]
 while nodes[-1]<R*R:
  nxt=nodes[-1]+max(F(1,1000),F(round(min(step*float(1+nodes[-1]),0.20*(float(nodes[-1])**0.5+1))*10**9),10**9))
  nodes.append(min(nxt,F(R*R)))
 ys=[]
 def q(v):return F(str(format(float(v),'.16g')))
 for i,s in enumerate(nodes):
  x=max(1e-5,float(s)**0.5);h,v=sol.sol(x);h=q(h);v=q(v/(2*x))
  if i==0:v=-h/8;w=(h**3+h/8)/12
  else:
   if i==len(nodes)-1:h=F(1,R)
   w=q(float(h)**3/4-(float(h)/4+2*float(v))/float(s))
  ys.append([str(h),str(v),str(w)])
 return {'R':R,'nodes':[str(s) for s in nodes],'jets':ys}
if __name__=='__main__':
 if '--generate' in sys.argv:
  c=[generate(R,float(sys.argv[-1])) for R in (20,40,80)]
  (P/'core_certificates_v4.json').write_text(json.dumps(c,separators=(',',':'))+'\n')
 else:c=json.loads((P/'core_certificates_v4.json').read_text())
 out=[]
 for a in c:
  r=verify(a);out.append(r);print(r,flush=True)
 (P/'core_cert_results_v4.json').write_text(json.dumps(out,indent=2)+'\n')
