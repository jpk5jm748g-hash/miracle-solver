#!/usr/bin/env python3
"""Independent 3x5 witness and exact local transition in the low spectral window."""
import itertools as it, math, json, sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np, scipy
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh
from threadpoolctl import threadpool_limits
X,Y,N=3,5,5;M=X*Y;D=math.comb(2*M,N)
O=np.array(list(it.combinations(range(2*M),N)),dtype=np.int64);S=np.sum(1<<O,axis=1);k=np.argsort(S);S=S[k];O=O[k]
idx=lambda s:np.searchsorted(S,s)
occ=(S[:,None]>>np.arange(2*M))&1;n=occ[:,::2]+occ[:,1::2]
di=2*np.sum(occ[:,1::2]-occ[:,::2]+2*occ[:,::2]*occ[:,1::2],axis=1)
T=[np.array([[1,1j],[1j,-1]]),np.array([[1,1],[-1,-1]])];rows=[[],[]];cols=[[],[]];vals=[[],[]]
for y,x in it.product(range(Y),range(X)):
 a=y*X+x
 for ax,(dx,dy) in enumerate(((1,0),(0,1))):
  b=((y+dy)%Y)*X+(x+dx)%X;di+=2*n[:,a]*n[:,b]
  for j,k in it.product(range(2),repeat=2):
   u,w=2*b+j,2*a+k;sel=np.flatnonzero((occ[:,w]==1)&(occ[:,u]==0));mask=((1<<max(u,w))-1)^((1<<(min(u,w)+1))-1)
   sg=1-2*(np.bitwise_count(S[sel]&mask).astype(np.int64)%2)
   rows[ax].append(idx(S[sel]^(1<<u)^(1<<w)));cols[ax].append(sel);vals[ax].append(sg*T[ax][j,k])
A=[coo_matrix((np.concatenate(vals[a]),(np.concatenate(rows[a]),np.concatenate(cols[a]))),shape=(D,D)).tocsr()/2 for a in range(2)]
del rows,cols,vals,n
H2=diags(di,dtype=np.int64).tocsr().astype(complex)
for a in A:H2+=2*(a+a.getH())
H2.eliminate_zeros();ar=H2.real.astype(np.int64).tocsr();ai=H2.imag.astype(np.int64).tocsr()
assert not (ar-ar.T).nnz and not (ai+ai.T).nnz
assert np.all(H2.data.real==np.rint(H2.data.real)) and np.all(H2.data.imag==np.rint(H2.data.imag))
def lift(perm):
 o=perm[O];sg=np.ones(D,dtype=np.int8)
 for i,j in it.combinations(range(N),2):sg*=1-2*(o[:,i]>o[:,j]).astype(np.int8)
 return idx(np.sum(1<<o,axis=1)),sg
orb=[];sgn=[]
for dx,dy in it.product(range(X),range(Y)):
 p,s=lift(np.array([2*(((j//2//X+dy)%Y)*X+(j//2%X+dx)%X)+j%2 for j in range(2*M)]));orb.append(p);sgn.append(s)
orb=np.array(orb);sgn=np.array(sgn);reps=np.flatnonzero(np.min(orb,axis=0)==np.arange(D));R=len(reps)
for j in [Y,1]:
 p,sg=orb[j],sgn[j];zz=H2[p,:][:,p].multiply(sg[:,None]).multiply(sg[None,:])-H2;zz.eliminate_zeros();assert not zz.nnz
# k=(1,1) approximate witness only. Exact checks follow on full space.
ph=np.exp(-2j*np.pi*np.array([dx/X+dy/Y for dx,dy in it.product(range(X),range(Y))]))
B=coo_matrix(((ph[:,None]*sgn[:,reps]).ravel(),(orb[:,reps].ravel(),np.tile(np.arange(R),M))),shape=(D,R)).tocsr();B.sum_duplicates();norm=np.sqrt(np.asarray(abs(B).power(2).sum(axis=0)).ravel());ok=norm>1e-8
B=B[:,ok]@diags(1/norm[ok]);Z=(B.getH()@H2@B)/2;Z=(Z+Z.getH())/2
with threadpool_limits(limits=1):
 rng=np.random.default_rng(20261201);e,v=eigsh(Z,k=1,which='SA',v0=rng.normal(size=Z.shape[0])+1j*rng.normal(size=Z.shape[0]),tol=1e-12,ncv=40,maxiter=1500)
print('trial',e[0],flush=True)
W=2**40;v=B@v[:,0];xx=np.rint(v.real*W).astype(np.int64);yy=np.rint(v.imag*W).astype(np.int64)
def nontriv(a,group):
 b=len(group)*a.copy()
 for j in group:b[orb[j]]-=sgn[j]*a
 return b
xx=nontriv(nontriv(xx,list(range(0,M,Y))),list(range(Y)));yy=nontriv(nontriv(yy,list(range(0,M,Y))),list(range(Y)))
for a in (xx,yy):
 for group in (list(range(0,M,Y)),list(range(Y))):
  b=np.zeros(D,dtype=np.int64)
  for j in group:b[orb[j]]+=sgn[j]*a
  assert not np.any(b)
row=int(np.asarray((abs(ar)+abs(ai)).sum(1)).max());mx=max(int(abs(xx).max()),int(abs(yy).max()));assert row*mx<2**62
rx=ar@xx-ai@yy;ry=ar@yy+ai@xx
E=F(-9942361431,10**9);rad=F(1,10**6)
nn=sum(int(x)**2 for x in xx)+sum(int(y)**2 for y in yy)
rr=sum((E.denominator*int(a)-2*E.numerator*int(x))**2 for a,x in zip(rx,xx))+sum((E.denominator*int(a)-2*E.numerator*int(y))**2 for a,y in zip(ry,yy))
rel=F(rr,4*E.denominator**2*nn);assert nn>0 and rel<rad*rad
# Exact antiunitary partners (each reverses one component of momentum).
perm_x=np.array([2*((j//2//X)*X+(-(j//2%X))%X)+j%2 for j in range(2*M)])
perm_y=np.array([2*((-(j//2//X))%Y*X+j//2%X)+j%2 for j in range(2*M)])
px,sx=lift(perm_x);py,sy=lift(perm_y);sy=sy*(1-2*((O%2).sum(1)%2)).astype(np.int8)
for p,s in [(px,sx),(py,sy)]:
 assert np.array_equal(p[p],np.arange(D)) and np.all(s*s[p]==1)
 z=H2.conjugate()[p,:][:,p].multiply(s[:,None]).multiply(s[None,:])-H2;z.eliminate_zeros();assert z.nnz==0
# Action by real signed permutation and conjugation, using source -> destination convention.
def anti(x,y,p,s):
 a=np.empty_like(x);b=np.empty_like(y);a[p]=s*x;b[p]=-s*y;return a,b
v1=anti(xx,yy,px,sx);v2=anti(xx,yy,py,sy);v3=anti(*v1,py,sy)
# exact dot products use arbitrary-size integers, not binary64
x=xx.astype(object);y=yy.astype(object)
def overlap(pair,sel=None):
 a,b=map(lambda x:x.astype(object),pair)
 if sel is None: return F(int(x@a+y@b),nn),F(int(x@b-y@a),nn)
 return F(int(x[sel]@a[sel]+y[sel]@b[sel]),nn),F(int(x[sel]@b[sel]-y[sel]@a[sel]),nn)
# Since H2 partner covariance exact, their energy residuals are identical.
# For Q=1_{(-infinity,-9.8]}(H), normalized projection differs from trial by
# <=sqrt(2)*rad/(cut-E) < 1e-5. Any unit-vector matrix element changes <=2e-5.
cut=F(-49,5);dist=cut-E;d=F(1,100000);assert 2*rad**2<d*d*dist*dist
records=[];best=None
for name,pair in [('RxK',v1),('RyZK',v2),('both',v3)]:
 g=overlap(pair)
 for orbidx in range(2*M):
  m=overlap(pair,occ[:,orbidx]==1)
  # conservative lower abs(matrix element) by either exact component;
  # upper abs overlap by l1. inf over scalar c may restrict to real [0,1].
  lb=max(map(abs,m))-sum(map(abs,g))-4*d
  r={'partner':name,'orbital':orbidx,'overlap':[str(i) for i in g],'matrix_element':[str(i) for i in m],'lower_bound':str(lb),'lower_bound_float':float(lb)}
  records.append(r)
  if best is None or lb>F(best['lower_bound']):best=r
assert F(best['lower_bound'])>F(1,20),best
result={'status':'PASS','dimension':D,'witness_sector_proposal':[1,1],'energy_center':str(E),'radius':str(rad),'relative_residual_squared':str(rel),'norm_squared':str(nn),'row_bound':row,'witness_max':mx,'spectral_cut':str(cut),'normalized_projection_error_upper':str(d),'best_local_certificate':best,'all_local_certificates':records,'scope':'actual full low-energy spectral window; rank and ground-energy count not asserted'}
print(json.dumps({k:v for k,v in result.items() if k!='all_local_certificates'}),flush=True)
if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+'\n')
