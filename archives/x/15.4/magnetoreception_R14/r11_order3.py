"""Deterministic support-Galerkin candidate and exact residual certificate.
No trajectory sampling. Frozen R9 target; exact rational local proxy + exact row error.
All retained and omitted residual components included. Python/NumPy/SciPy locally.
"""
import os
for a in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[a]='1'
import numpy as np, scipy, json, itertools, math, time, sys, argparse, hashlib
from fractions import Fraction as F
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve, gmres, LinearOperator, spilu, lsmr
from pathlib import Path
ROOT=Path(__file__).resolve().parent
DIMS=[2,3,3,2,2,3,2,2,2,2]; E=(0,4); N=[i for i in range(10) if i not in E]; d=math.prod(DIMS); assert d==3456
PGRID=2**20; QGRID=2**20

def basis(n):
 def sym(i,j,im=False):
  a=np.zeros((n,n),complex);a[i,j]=-1j if im else 1;a[j,i]=1j if im else 1;return a
 if n==2:return [np.eye(2),sym(0,1),sym(0,1,True),np.diag([1,-1])]
 a,b,c,e=sym(0,1),sym(1,2),sym(0,1,True),sym(1,2,True)
 return [np.eye(3),a+b,c+e,np.diag([1,0,-1]),a-b,c-e,sym(0,2),sym(0,2,True),np.diag([1,-2,1])]
B=[basis(n) for n in DIMS]; NR=[np.array([round(np.vdot(a,a).real) for a in bs],np.int64) for bs in B]
for bs in B:
 for i,a in enumerate(bs):
  for j,b in enumerate(bs):
   if i!=j:assert np.vdot(a,b)==0
M=[len(x) for x in B]; STR=np.array([math.prod(M[i+1:]) for i in range(len(M))],np.int64); SIZE=math.prod(M)

def encode(a):return sum(i*s for i,s in zip(a,STR))
def states(k):
 ids=[]
 for r in range(k+1):
  for sites in itertools.combinations(N,r):
   for vals in itertools.product(*(range(1,M[i]) for i in sites)):
    a=sum(v*STR[i] for i,v in zip(sites,vals))
    ids.extend(a+i*STR[E[0]]+j*STR[E[1]] for i in range(4) for j in range(4))
 return np.array(sorted(ids),np.int64)

def digits(ids):return np.stack([(ids//s)%m for s,m in zip(STR,M)],axis=1)

def embed(sites,vals):
 a=sp.csr_matrix([[1.+0j]]); mp=dict(zip(sites,vals))
 for i,n in enumerate(DIMS):a=sp.kron(a,sp.csr_matrix(B[i][mp.get(i,0)]),format='csr')
 a.eliminate_zeros();return a

# local Hamiltonian terms: scalar, one-body, e-e and e-nucleus.
SUP=[()]+[(i,) for i in range(10)]+[E]+[tuple(sorted((e,j))) for e,ns in [(0,[1,2,3]),(4,[5,6,7,8,9])] for j in ns]
def hterms(h):
 hh=(h+h.getH())*.5; result=[];approx=sp.csr_matrix(h.shape,dtype=complex)
 for sites in SUP:
  for vals in itertools.product(*(range(1,M[i]) for i in sites)):
   t=embed(sites,vals);norm=int(np.prod([NR[i][dict(zip(sites,vals)).get(i,0)] for i in range(10)]));coef=np.sum(t.conj().multiply(hh).data).real/norm
   n=round(float(coef)*PGRID)
   if n:result.append((sites,vals,F(n,PGRID)));approx+=n*t
 assert sum(abs(int(c*PGRID))*4 for _,_,c in result)<2**53
 approx=approx.tocsr();approx.eliminate_zeros(); h=h.tocsr();ht=h.getH().tocsr()
 # exact row l1 difference with exact Hermitian part of original binary64 input
 errs=[]
 def row(x,i):return {int(j):complex(v) for j,v in zip(x.indices[x.indptr[i]:x.indptr[i+1]],x.data[x.indptr[i]:x.indptr[i+1]])}
 for i in range(d):
  a,b,c=row(h,i),row(ht,i),row(approx,i);e=F(0)
  for j in a.keys()|b.keys()|c.keys():
   u,v,w=a.get(j,0j),b.get(j,0j),c.get(j,0j)
   assert w.real==int(w.real) and w.imag==int(w.imag)
   e+=abs((F(u.real)+F(v.real))/2-F(int(w.real),PGRID))+abs((F(u.imag)+F(v.imag))/2-F(int(w.imag),PGRID))
  errs.append(e)
 return result,max(errs)

# Local transition list. The local basis is orthogonal, integer-valued,
# so every trace inner product is computed exactly with small integers.
from functools import lru_cache
@lru_cache(None)
def trans(sites,vals,kind):
 bs=[list(itertools.product(*(range(M[i]) for i in sites)))] [0]
 def matrix(v):
  a=np.ones((1,1),complex)
  for i,j in zip(sites,v):a=np.kron(a,B[i][j])
  return a
 o=matrix(vals); allm=[matrix(v) for v in bs];out=[]
 for v,x in zip(bs,allm):
  if kind=='h':z=-1j*(o@x-x@o)
  elif kind=='anti':z=o@x+x@o
  else:raise ValueError(kind)
  for w,y in zip(bs,allm):
   p=np.vdot(y,z);assert p.imag==0 and p.real==round(p.real)
   if p.real:out.append((v,w,F(int(p.real),round(np.vdot(y,y).real))))
 # Independently verify each transfer column using a common integer scale.
 common=math.lcm(*(int(round(np.vdot(y,y).real)) for y in allm))
 for v,x in zip(bs,allm):
  z=-1j*(o@x-x@o) if kind=='h' else o@x+x@o
  rec=np.zeros_like(z)
  for a,b,c in out:
   if a==v:assert (common*c).denominator==1;rec+=int(common*c)*allm[bs.index(b)]
  assert np.array_equal(rec,common*z)
 return out

def sparse_generator(terms,ks,kt,k,dual):
 ins=states(k);outs=states(k+1);dig=digits(ins);look=np.full(SIZE,-1,np.int32);look[outs]=np.arange(len(outs),dtype=np.int32)
 # use universal denominator, all transfer denominators divide 36; rates /20 or /80.
 den=PGRID*720
 R=[];C=[];V=[]
 def local(sites,vals,coef,kind):
  for a,b,t in trans(sites,vals,kind):
   c=coef*t*den;assert c.denominator==1
   if not c:continue
   mask=np.ones(len(ins),bool)
   for i,j in zip(sites,a):mask &= dig[:,i]==j
   ix=np.flatnonzero(mask);iy=look[ins[ix]+sum((y-x)*STR[i] for i,x,y in zip(sites,a,b))]
   assert np.all(iy>=0)
   if len(ix):R.append(iy);C.append(ix);V.append(np.full(len(ix),int(c),np.int64))
 for sites,vals,c in terms:local(sites,vals,-c if dual else c,'h')
 # K=kt I+(ks-kt)P, P=(I-XX-YY-ZZ)/4.
 local((),(),-(kt+(ks-kt)/4)/2,'anti')
 for j in (1,2,3):local(E,(j,j),(ks-kt)/8,'anti')
 # exact diagonal local Lindblad damping in the irreducible tensor basis.
 decay=decay20(dig); # integer units 1/20 /us
 R.append(look[ins]);C.append(np.arange(len(ins)));V.append(-decay*(den//20))
 assert sum(max(abs(int(v.min())),abs(int(v.max()))) for v in V if len(v))<2**63-1 # each local transfer has unique output rows
 L=sp.coo_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(len(outs),len(ins))).tocsr();L.eliminate_zeros()
 return L,ins,outs,den

def decay20(a):
 v=np.zeros(len(a),np.int64)
 for i in E:v+=np.isin(a[:,i],[1,2])*(4 if i==0 else 6)
 for i in N:v+=np.where(a[:,i]==0,0,np.where((a[:,i]<=3),3,9))
 return v

def spinweight(ids):
 a=digits(ids);w=np.ones(len(ids),np.int64)
 for i,n in enumerate(NR):w*=n[a[:,i]]
 return w

def vecP(ids):
 # 4P=I-XX-YY-ZZ
 a=np.zeros(len(ids),np.int64);a[np.searchsorted(ids,0)]=1
 for j in (1,2,3):a[np.searchsorted(ids,j*(STR[E[0]]+STR[E[1]]))]=-1
 return a

def solve(L,b,k,den,dual):
 ids=states(k+1);m=len(ids);w=spinweight(ids)/d;D0=(14+decay20(digits(ids)))/20
 ww=np.sqrt(np.r_[w/D0*(3/11 if dual else 11/3),w/D0*(8/11 if dual else 11/8)])
 A=(-L.astype(float)/den).multiply(ww[:,None]).tocsr();rhs=b*ww
 # column equilibration; numerical candidate only, exact certification below.
 c=np.sqrt(np.asarray(A.power(2).sum(axis=0)).ravel());assert np.all(c>0)
 A=A.multiply(1/c).tocsr()
 res=lsmr(A,rhs,atol=1e-10,btol=1e-10,maxiter=400 if k<2 else (250 if k==2 else 220))
 x=res[0]/c
 print('LSMR',k,dual,'stop',res[1],'iterations',res[2],'residual',res[3],flush=True)
 assert np.isfinite(x).all()
 return np.rint(x*QGRID).astype(np.int64)

def blocks(Ls,ins,outs,den,dual):
 n=len(ins);m=len(outs);idx=np.searchsorted(outs,ins);Id=sp.csr_matrix((np.full(n,den//10,dtype=np.int64),(idx,np.arange(n))),shape=(m,n));a,b=Ls
 return sp.bmat([[a-8*Id,(8 if dual else 3)*Id],[(3 if dual else 8)*Id,b-3*Id]],format='csr')

def residual(L,x,bnumer,den):
 # bnumer/40 = true source. Exact integer residual R=(b+L*x)/(den*QGRID).
 assert den%40==0
 # provable overflow bound: max l1 row * max |x| + source contribution.
 assert int(np.max(np.abs(L.data)))*int(np.max(np.diff(L.indptr)))<2**63-1
 mr=int(np.abs(L).sum(axis=1).max());mx=int(np.max(np.abs(x)));bs=int(np.max(abs(bnumer)))*(den//40)*QGRID
 assert mr*mx+bs < 2**63-1,(mr,mx,bs)
 return L@x+bnumer*(den//40)*QGRID

def scalar(a,b,w):return sum(int(x)*int(y)*int(z) for x,y,z in zip(a,b,w))

def sqnorm(r,ids,scale,dual,energy):
 n=len(ids);w=spinweight(ids);D0=14+decay20(digits(ids));total=F(0)
 for s,pi in enumerate([F(3,11),F(8,11)]):
  v=r[s*n:(s+1)*n];p=pi if dual else 1/pi
  if energy:
   for a in np.unique(D0):
    z=D0==a;total+=p*F(20*scalar(v[z],v[z],w[z]),int(a)*d*scale**2)
  else:total+=p*F(scalar(v,v,w),d*scale**2)
 return total

def sqrtup(q,bits=48):
 a=math.isqrt((q.numerator<<(2*bits))//q.denominator);return F(a+1,2**bits) if F(a*a,2**(2*bits))<q else F(a,2**bits)

def enc(q):return [q.numerator,q.denominator]

def calc(theta,k,Hs,errs,verify_frozen=False):
 ks=[F(6,5),F(9,10)];kt=[F(7,10),F(11,10)];GG=[]
 for dual in [False,True]:
  a,ins,outs,den=sparse_generator(Hs[0],ks[0],kt[0],k,dual);b,_,_,_=sparse_generator(Hs[1],ks[1],kt[1],k,dual);GG.append(blocks([a,b],ins,outs,den,dual))
 n=len(ins);m=len(outs);p=vecP(ins);po=vecP(outs)
 bp=np.r_[40*p,np.zeros(n,np.int64)];fp=np.r_[12*p,9*p] # kS*P, denominator 40
 bo=np.r_[40*po,np.zeros(m,np.int64)];fo=np.r_[12*po,9*po]
 # correct F numerator: kS*(4P)/4*40 = (12,9)*(4P)
 candidate=f"r11_candidate_{theta}_{k}.npz"
 if verify_frozen:
  data=np.load(candidate);assert np.array_equal(data['indices'],ins);x=data['x'];y=data['y'];assert x.dtype==y.dtype==np.int64 and len(x)==len(y)==2*n
 else:
  x=solve(GG[0],bo/40,k,den,False);y=solve(GG[1],fo/40,k,den,True)
  np.savez_compressed(candidate,indices=ins,x=x,y=y)
 r=residual(GG[0],x,bo,den);s=residual(GG[1],y,fo,den);scale=den*QGRID
 ii=np.searchsorted(outs,ins);ri=np.r_[r[ii],r[m+ii]];w=np.tile(spinweight(ins),2)
 center=F(scalar(fp,x,w),40*QGRID*d)+F(scalar(y,ri,w),QGRID*scale*d)
 nr=sqnorm(r,outs,scale,False,True);ns=sqnorm(s,outs,scale,True,True);rad=sqrtup(nr*ns)/2
 # Complete the square: ||e-D0^-1 r/2||_D0 <= ||r||_D0^-1/2.
 ww=np.tile(spinweight(outs),2);D0=np.tile(14+decay20(digits(outs)),2);cross=F(0)
 for a in np.unique(D0):
  mask=D0==a;cross+=F(20*scalar(r[mask],s[mask],ww[mask]),int(a)*d*scale**2)
 center+=cross/2
 # ordinary HS residual bound for comparison
 plain=sqrtup(sqnorm(r,outs,scale,False,False)*sqnorm(s,outs,scale,True,False))/F(7,10)
 perturb=max(errs)/F(7,10);total=rad+perturb
 res=dict(theta=theta,degree=k,retained=2*n,residual_dimension=2*m,center=float(center),center_exact=enc(center),energy_radius=float(rad),plain_radius=float(plain),H_error=float(perturb),radius=float(total),interval=[float(max(F(0),center-total)),float(min(F(1),center+total))],interval_exact=[enc(max(F(0),center-total)),enc(min(F(1),center+total))],r_energy_sq=enc(nr),s_energy_sq=enc(ns),local_h_error=[enc(v) for v in errs],round_grid=QGRID,den=den,nnz=[g.nnz for g in GG])
 print(res,flush=True);return res

def verify_local_relaxation():
 for i,bs in enumerate(B):
  if i in E:ops=[(bs[3],8 if i==0 else 12)] # 80 * rate
  elif DIMS[i]==2:ops=[(bs[j],3) for j in (1,2,3)]
  else:ops=[(bs[j],6 if j in (1,2) else 12) for j in (1,2,3)]
  for j,x in enumerate(bs):
   idx=np.zeros((1,10),np.int64);idx[0,i]=j;rate=decay20(idx)[0]
   z=sum(c*(2*o@x@o-o@o@x-x@o@o) for o,c in ops)
   assert np.array_equal(z,-8*rate*x),(i,j,z,rate)
 print('Local relaxation: all basis modes verified by exact small-integer identities.',flush=True)

def main():
 verify_local_relaxation()
 ap=argparse.ArgumentParser();ap.add_argument('--degree',type=int,default=3,choices=[3]);ap.add_argument('--verify-frozen',action='store_true');args=ap.parse_args();t=time.time();man=json.load(open('r9_H_manifest.json'));out=[]
 for th in (0,90):
  hh=[];ee=[]
  for s in (0,1):
   p=Path(f'r9_H_{th}_{s}.npz');assert hashlib.sha256(p.read_bytes()).hexdigest()==man[p.name];h,e=hterms(sp.load_npz(p));hh.append(h);ee.append(e);print('terms',th,s,len(h),float(e),flush=True)
  for k in [args.degree]:out.append(calc(th,k,hh,ee,args.verify_frozen))
 q=[]
 for k in [args.degree]:
  a,b=[v for v in out if v['degree']==k];al,au=map(lambda z:F(*z),a['interval_exact']);bl,bu=map(lambda z:F(*z),b['interval_exact']);q.append(dict(degree=k,center=b['center']-a['center'],interval=[float(bl-au),float(bu-al)],interval_exact=[enc(bl-au),enc(bu-al)]))
 info=dict(dim=d,degree=args.degree,results=out,contrast=q,python=sys.version,numpy=np.__version__,scipy=scipy.__version__,runtime_s=time.time()-t)
 Path(f'r11_order3_{args.degree}' + ('_frozen' if args.verify_frozen else '') + '.json').write_text(json.dumps(info,indent=2)+'\n');print('CONTRAST',q,'elapsed',time.time()-t,flush=True)
if __name__=='__main__':main()
