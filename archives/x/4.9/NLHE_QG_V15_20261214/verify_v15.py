"""V15 exact joint gate/load certificate, using V10's manifested higher tensor bounds.
All assertions in certificate section are rational; floating inverse supplies center only.
Separate finite-band lead numerical diagnostics follow.
"""
from fractions import Fraction as F
from pathlib import Path
import json,csv,platform,math
import numpy as np
from device_model_v5 import H,N,M,masks,G,sites,mu
from scipy.optimize import root, minimize_scalar
from numpy.polynomial.legendre import leggauss
P=Path(__file__).parent
S=10**16; t=F(1,100); half=F(1,2)
R=np.rint(G.real*S).astype(np.int64).astype(object); J=np.rint(G.imag*S).astype(np.int64).astype(object)
K=np.vectorize(int,otypes=[object])(7081*np.eye(N,dtype=object)-2500*np.rint(2*H).astype(object))
ER=5000*S*np.eye(N,dtype=object)-(K@R-5000*J); EI=-(K@J+5000*R)
eps=F(N*int(max(abs(x)+abs(y) for x,y in zip(ER.flat,EI.flat))),5000*S)
class I:
 def __init__(self,a,b=None):self.l=F(a);self.h=F(a if b is None else b);assert self.l<=self.h
 def __add__(self,o):o=cast(o);return I(self.l+o.l,self.h+o.h)
 __radd__=__add__
 def __neg__(self):return I(-self.h,-self.l)
 def __sub__(self,o):return self+-cast(o)
 def __rsub__(self,o):return cast(o)+-self
 def __mul__(self,o):o=cast(o);v=[a*b for a in (self.l,self.h) for b in (o.l,o.h)];return I(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,o):o=cast(o);assert o.l*o.h>0;return self*I(1/o.h,1/o.l)
 def mag(self):return max(abs(self.l),abs(self.h))
 def widen(self,e):return I(self.l-e,self.h+e)
 def out(self):return [str(self.l),str(self.h)]
def cast(o):return o if isinstance(o,I) else I(o)
def mm(A,B):a,b=A;c,d=B;return a@c-b@d,a@d+b@c
def adj(A):return A[0].T,-A[1].T
Tb={}; T1={}
for p in [2,3]:
 for q in range(4):
  if p==q:continue
  pi,qi=masks[p],masks[q]; n=min(len(pi),len(qi));
  center=F(4*int(sum(R[i,j]**2+J[i,j]**2 for i in pi for j in qi)),S*S)
  Tb[p,q]=I(center).widen(4*n*eps*(2+eps))
  A=(R[pi,:],J[pi,:]); B=(R[:,qi],J[:,qi]); D=(R[np.ix_(pi,qi)],J[np.ix_(pi,qi)])
  aa=8*np.diag(mm(mm(B,adj(D)),A)[0]).reshape(M,2).sum(1)
  err=24*n*eps*(1+eps)**2
  T1[p,q]=[I(F(int(x),S**3)).widen(err) for x in aa]
# Transmission Taylor series in diagonal B=U-eI. V10 local tensor certificate is inherited.
cert=json.loads((P/'certificate_v10_gate.json').read_text()); A=[F(x) for x in cert['row_tensor_bounds']]
local=[[F(x) for x in row['local_tensor_bounds']] for row in cert['rows']]
assert [tuple(row['site']) for row in cert['rows']]==sites
# For k>=4, simpler uniform total row bound: sum_q 4*n*(k+1) using ||G0||<=1.
# n sum <=24 (three other terminals, 8 orbitals per probe); each derivative adds k.
# Use rational series with tail bound by ratio <=2w for (k+1) and <=3w for k(k+1).
Ktail=96
# bound sum_{k>=4}96(k+1)w^k and derivative restricted to k>=4.
def tail(w):return Ktail*5*w**4/(1-2*w)
def dtail(w):return Ktail*20*w**3/(1-3*w)
# At zero probe voltage only odd k survive the bipolar average.
def dodd_tail(w):return Ktail*30*w**4/(1-4*w*w)
# At all drive-hull points a crude resolvent-based row bound via actual equilibrium Frobenius.
# For |B|<=t, 8 sqrt(n*T0/4)*t+4 n*t^2; use rational ceil square root.
def sqrtup(x):d=10**10;return F(math.isqrt(x.numerator*d*d//x.denominator)+1,d)
c0=Tb[2,0]+Tb[2,1];d0=Tb[3,0]+Tb[3,1]
cmin=min(sum(Tb[p,q].l-8*sqrtup(F(min(len(masks[p]),len(masks[q])))*Tb[p,q].h/4)*t-4*min(len(masks[p]),len(masks[q]))*t*t for q in [0,1]) for p in [2,3]);assert cmin>F('0.43')
# Leading injection Q_p = sum_q [-a_q T1(u)+a_q^2 T1(1)/2].
a=[half,-half]; qconst=[]; qcoef=[]
for p in [2,3]:
 qconst.append(sum(a[q]**2/2*sum(T1[p,q]) for q in [0,1])); qcoef.append([-sum(a[q]*T1[p,q][s] for q in [0,1]) for s in range(M)])
# All-polarity injection at v=0: k even cancels, remainder <= t/2 * (A3*t^3 + tail(t)).
injerr=t/2*(A[2]*t**3+tail(t));
rad=sum(t*t*(qconst[i].mag()+half*sum(x.mag() for x in qcoef[i]))+injerr for i in range(2))/cmin
assert rad<t/2
# At endpoint |e|<=rad, averaged transmissions: first order cancels gate; retain -e T1.
w=t/2+rad; jacerr=A[0]*rad+A[1]*w*w+A[2]*w**3+tail(w)
C=c0.widen(jacerr);D=d0.widen(jacerr);assert C.l>0 and D.l>0
# derivative F_p(v,u)/t^2 at v=0 differs from qcoef by integral over even D_sT, k odd >=3.
# At nonzero v, both endpoint integrals change by lengths |v_p|, |v_q|;
# average of sigma D_sT at fixed endpoint cancels k=1; for k=2 the bound is 2*l2*t/2,
# for k>=3 use k*l_k*w^(k-1) (safe even without cancellation).
# Sum row local coefficient norms; <=2*rad times supremum, safe for both endpoints.
rows=[]
for s in range(M):
 l1,l2,l3=local[s]
 e0=half*(3*l3*t*t+dodd_tail(t))
 e1=2*rad/t*(l2*t+3*l3*w*w+dtail(w))
 e=e0+e1
 f2=qcoef[0][s].widen(e); f3=qcoef[1][s].widen(e)
 num=-(D*f2-C*f3); n0=-(d0*qcoef[0][s]-c0*qcoef[1][s]);assert n0.l*n0.h>0
 sign=1 if n0.l>0 else -1
 assert num.l>0 if sign==1 else num.h<0, (s,float(num.l),float(num.h),float(e))
 margin=min(abs(n0.l),abs(n0.h)); gap=min(abs(num.l),abs(num.h)); assert gap>F('0.905')*max(abs(n0.l),abs(n0.h))
 rows.append({'site':sites[s],'sign':sign,'numerator':num.out(),'leading_numerator':n0.out(),'relative_remaining_margin':float(gap/margin)})
print('CERT joint derivative signs',len(rows),'rad',float(rad),'jacerr',float(jacerr),'min relative margin',min(x['relative_remaining_margin'] for x in rows),flush=True)
# The negative corner is V7 gate. Recompute opposite fixed-gate open and loaded outputs
# with float diagnostics; exact comparison of power below via rational bound, no float proof.
neg=[F(-r['sign'],2) for r in rows]; pos=[-x for x in neg]
with (P/'gate_weights_v7.csv').open() as fp:
 gate_rows=list(csv.DictReader(fp))
assert len(gate_rows)==M and all((0 if x>0 else 1)==int(r['gate_terminal']) and tuple(int(r[k]) for k in ['x','y','z'])==site for x,r,site in zip(neg,gate_rows,sites))
# Uniform analytical power upper based on exact open voltage bound, r_min; sharpen for opposite using
# rational point-residual integration as in V14, followed by fixed-corner optimality certificate.
print('equilibrium injection constants', [float(x.l) for x in qconst],flush=True)
# Direct rational transmission at arbitrary rational energy and potentials; same residual as V14.
def exact_trans(E,U):
 from math import lcm
 from device_model_v5 import green
 g=green(float(E),np.array(list(map(float,U))))
 X=np.rint(g.real*S).astype(np.int64).astype(object);Y=np.rint(g.imag*S).astype(np.int64).astype(object)
 d=[E-u for u in U]; den=lcm(2,*(z.denominator for z in d));a=np.array([int(z*den) for z in d],object)
 H2=np.rint(2*H).astype(int); HX=np.zeros((N,N),object);HY=HX.copy()
 for i in range(N):
  for j in np.flatnonzero(H2[i]):HX[i]+=int(H2[i,j])*X[j];HY[i]+=int(H2[i,j])*Y[j]
 er=-(a[:,None]*X-den//2*HX-den*Y);ei=-(a[:,None]*Y-den//2*HY+den*X)
 for i in range(N):er[i,i]+=den*S
 err=F(N*int(max(abs(x)+abs(y) for x,y in zip(er.flat,ei.flat))),den*S)
 out={}
 for p in range(4):
  for q in range(p+1,4):
   n=min(len(masks[p]),len(masks[q]));val=F(4*int(sum(X[i,j]**2+Y[i,j]**2 for i in masks[p] for j in masks[q])),S*S)
   out[p,q]=out[q,p]=I(val).widen(4*n*err*(2+err))
 return out
# Numeric finite-band and wide-band direct current integrals, for centers/diagnostics only.
x,wg=leggauss(12); x=(x+1)/2;wg=wg/2; eye=np.eye(N)
from device_model_v5 import matT
def numeric_cur(v,u,band=None):
 out=np.zeros((2,4));u=np.repeat(np.array(list(map(float,u))),2)
 for i,sg in enumerate([1,-1]):
  vs=np.r_[sg*.005,-sg*.005,v];U=sg*.01*u
  for p in range(4):
   for q in range(p+1,4):
    delta=vs[p]-vs[q];val=0.
    for xx,ww in zip(x,wg):
     e=vs[q]+xx*delta
     if band is None: sigma=-1j; gam=2.
     else: sigma=e/(2*band)-1j*np.sqrt(1-(e/(2*band))**2);gam=-2*sigma.imag
     g=np.linalg.inv((mu+e-sigma)*eye-H-np.diag(U))
     val+=ww*gam**2*np.sum(abs(g[np.ix_(masks[p],masks[q])])**2)
    out[i,p]+=delta*val;out[i,q]-=delta*val
 return out
def numeric_load(u,res,band=None):
 g=0 if np.isinf(res) else 1/res
 rt=root(lambda v:numeric_cur(v,u,band).mean(0)[2:]+g*(v[0]-v[1])*np.array([1,-1]),[0,0],tol=1e-10)
 assert np.max(abs(rt.fun))<1e-11
 return rt.x,float(g*(rt.x[0]-rt.x[1])**2)
# Certify exact derivative sign at endpoints for positive corner and finite-voltage at R=3.5.
# To compare corners tightly without costly optimization signs: use general V14-type regret bound
# with local resistance interval close to r0 AND exact output at common R.
# Bound voltage and optimal output using r_min/r_max at every load; obtain tighter regret by
# exact local T bound on full load using narrow actual v (for positive corner rad still tiny).
def exact_root(u,res,n=16):
 v,_=numeric_load(u,float(res)); v=[F(round(a*10**13),10**13) for a in v];
 out=[I(0),I(0)];
 for sg in [1,-1]:
  vs=[sg*t/2,-sg*t/2]+v; U=[sg*t*u[s] for s in range(M) for _ in range(2)]
  for p in [2,3]:
   for q in range(4):
    if p==q:continue
    length=vs[p]-vs[q]; a=I(0)
    for j in range(n+1):
     tr=exact_trans(F(7081,5000)+vs[q]+length*F(j,n),U)[p,q]
     a+=tr*(1 if j in [0,n] else 4 if j%2 else 2)
    err=abs(length)**5*4*math.factorial(5)*min(len(masks[p]),len(masks[q]))/(180*n**4)
    out[p-2]+=(a*(length/F(3*n))).widen(err)/2
 load=(v[0]-v[1])/res; err=( (out[0]+load).mag()+(out[1]-load).mag())/cmin
 vabs=abs(v[0]-v[1]); assert vabs>err
 return I(vabs-err,vabs+err),v,err
# Bound r from V10 row tensor sum jacerr, significantly tighter than V14 norm bound.
a0=Tb[2,3];b0=Tb[3,2]
AA=a0.widen(jacerr);BB=b0.widen(jacerr)
rr=(C+D)/(AA*D+BB*C+C*D);assert rr.l>0
# use R near fixed V14 optimum; sharp minimax bound across all gates.
res=F('3.4818'); rel=min(4*res*r/(res+r)**2 for r in [rr.l,rr.h]);print('joint r interval and relative power floor',float(rr.l),float(rr.h),float(rel),flush=True)
Vneg,_,_=exact_root(neg,res);Vpos,_,_=exact_root(pos,res)
Pneg=Vneg*Vneg/res;Ppos=Vpos*Vpos/res
assert rel>F('0.9999999'); assert Pneg.l>Ppos.h/rel or Ppos.l>Pneg.h/rel, (float(Pneg.l),float(Ppos.h/rel))
win='negative' if Pneg.l>Ppos.h/rel else 'positive';print('CERT corners',win, list(map(float,[Pneg.l,Pneg.h,Ppos.l,Ppos.h])),flush=True)
result={'scope':'clean 0K V14 loaded drive-only gates, t=.01; inherited higher tensor coefficients V10','inverse_residual':str(eps),'rad':str(rad),'cmin':str(cmin),'jacerr':str(jacerr),'r_interval':rr.out(),'fixed_load':str(res),'relative_floor':str(rel),'negative_power':Pneg.out(),'positive_power':Ppos.out(),'winner':win,'rows':rows,'environment':{'python':platform.python_version(),'numpy':np.__version__}}
(P/'certificate_v15.json').write_text(json.dumps(result,indent=2)+'\n')
with (P/'finite_band_v15.csv').open('w',newline='') as fp:
 wr=csv.writer(fp);wr.writerow(['band_hopping','v2','v3','output_power','voltage_difference'])
 for band in [None,10,100,1000]:
  v,p=numeric_load(neg if win=='negative' else pos,float(res),band);wr.writerow([band or 'wide',*v,p,v[0]-v[1]]);print('finite band',band,v,p,flush=True)
print('PASS',flush=True)
