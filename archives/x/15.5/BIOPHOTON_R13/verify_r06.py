#!/usr/bin/env python3
"""R06. Independent synthetic samples; exact confidence arithmetic conditional on ideal IID RTE sampling; floating point ray bias not bounded."""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt,factorial
import numpy as np,itertools,json,platform,sys,time,hashlib
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); a=np.load(P/'r04_arrays.npz'); H=a['H_RTE']; C=b['coords']; ports=b['ports']; dims=np.array([4,4,3]); M=80; N=48
assert hashlib.sha256((P/'figures/architecture_original.jpeg').read_bytes()).hexdigest()=='d3392ace989096f76bc6139e826dae3315cad9852b145fc6011ddcb8e154a2e9'
lut={tuple(p):i for i,p in enumerate(ports)}; G=[]
for sw in [False,True]:
 for flip in itertools.product([False,True],repeat=3):
  order=np.array([1,0,2] if sw else [0,1,2]); q=C[:,order].copy(); mask=np.array(flip); q[:,mask]=dims[mask]-1-q[:,mask]; v=np.ravel_multi_index(q.T,tuple(dims)); rows=[]
  for j,ax,sgn in ports:
   ax2=int(np.where(order==ax)[0][0]); rows.append(lut[v[j],ax2,sgn*(-1 if flip[ax2] else 1)])
  G.append((v,np.array(rows),sw,flip))
def full(r):return np.concatenate([r+M*i for i in range(3)])
Hs=sum(H[np.ix_(full(r),v)] for v,r,*_ in G)/16
R=[j for j,c in enumerate(C) if c[0]<=c[1]<=1 and c[2]<=1]; assert len(R)==6
n=1000000; seed=2026112906; sample=P/'r06_samples.npz'
if sample.exists():
 d=np.load(sample); hits=d['hits']; absorbed=d['absorbed']; escaped=d['escaped']; assert int(d['n'])==n and int(d['seed'])==seed and np.array_equal(d['reps'],R)
else:
 rng=np.random.default_rng(seed); hits=np.zeros((3,len(R),M),np.int64); absorbed=np.zeros((3,len(R)),np.int64); escaped=absorbed.copy(); t0=time.monotonic()
 pl=np.full((N,3,2),-1,int)
 for i,(j,ax,s) in enumerate(ports):pl[j,ax,int(s>0)]=i
 for band in range(3):
  ma=float(b['mu_a'][band]); mt=1/(3*float(b['D'][band])); assert 0<ma<mt
  for k,j in enumerate(R):
   for off in range(0,n,100000):
    pos=np.tile(C[j]+.5,(min(100000,n-off),1))
    while len(pos):
     m=len(pos); z=rng.uniform(-1,1,m); ph=rng.uniform(0,2*np.pi,m); rr=np.sqrt(1-z*z); v=np.c_[rr*np.cos(ph),rr*np.sin(ph),z]
     with np.errstate(divide='ignore',invalid='ignore'):dd=np.where(v>0,(dims-pos)/v,-pos/v)
     ax=dd.argmin(1); edge=dd[np.arange(m),ax]; step=rng.exponential(1/mt,m); out=step>=edge
     escaped[band,k]+=int(out.sum()); sel=np.flatnonzero(out & (abs(v[np.arange(m),ax])>=np.sqrt(.51)))
     if len(sel):
      q=np.clip(np.floor(pos[sel]+edge[sel,None]*v[sel]).astype(int),0,dims-1); aa=ax[sel]; sg=(v[sel,aa]>0).astype(int); q[np.arange(len(q)),aa]=np.where(sg>0,dims[aa]-1,0); ids=pl[np.ravel_multi_index(q.T,tuple(dims)),aa,sg]; assert min(ids)>=0; hits[band,k]+=np.bincount(ids,minlength=M)
     stay=~out; pp=pos[stay]+step[stay,None]*v[stay]; kill=rng.random(len(pp))<ma/mt; absorbed[band,k]+=int(kill.sum()); pos=pp[~kill]
   assert absorbed[band,k]+escaped[band,k]==n
   print('sample',band,j,'elapsed',round(time.monotonic()-t0,1),file=sys.stderr,flush=True)
 np.savez_compressed(sample,hits=hits,absorbed=absorbed,escaped=escaped,n=n,seed=seed,reps=R)
assert np.all(absorbed+escaped==n) and np.all(hits.sum(2)<=escaped)
def sq_up(x):
 s=10**12; assert x>=0; k=isqrt((x.numerator*s*s+x.denominator-1)//x.denominator); k+=int(Q(k*k,s*s)<x); return Q(k,s)
D=10**8; den=8*D; scale=[Q(28,125),Q(49,250),Q(7,50)]; L=Q(13)
assert sum(Q(13**k,factorial(k)) for k in range(21))>4*1920*20

cert_arrays={}
def test(sign,bd):
 U=[]; reps=[]; sizes=[]
 def char(f):return int(np.prod([s if flip else 1 for s,flip in zip(sign,f)]))
 for j,c in enumerate(C):
  if c[0]>1 or c[1]>1 or c[2]>1 or (c[2]==1 and sign[2]==-1) or (bd and tuple(c)==(1,1,1)):continue
  u=np.zeros(N,int)
  for v,r,sw,f in G:
   if not sw:u[v[j]]=char(f)
  U.append(u);reps.append(j);sizes.append(int(np.count_nonzero(u)))
 U=np.array(U).T; m=len(reps); raw=np.rint(np.linalg.pinv(Hs@U)*D).astype(np.int64); W=np.zeros_like(raw)
 for v,r,sw,f in G:
  if not sw:W+=char(f)*raw[:,full(r)]
 for v,r,sw,f in G:
  if not sw:assert np.array_equal(W[:,full(r)],char(f)*W)
 E=np.empty((m,m),object); Rg=np.empty((m,m),object)
 for jj,j in enumerate(reps):
  k=next(k for k,j0 in enumerate(R) if any(v[j0]==j for v,r,sw,f in G)); perms=[r for v,r,sw,f in G if v[R[k]]==j]
  for i in range(m):
   mu=Q(0); radius=Q(0); total_range=Q(0)
   for band in range(3):
    wi=[sum(int(W[i,band*M+r[c]]) for r in perms) for c in range(M)]; fac=scale[band]*sizes[jj]/(den*len(perms)); cnt=hits[band,k]
    s1=sum(w*int(h) for w,h in zip(wi,cnt)); s2=sum(w*w*int(h) for w,h in zip(wi,cnt)); var=Q(n*s2-s1*s1,n*(n-1))*fac**2; rng=(max([0]+wi)-min([0]+wi))*fac
    total_range+=rng; mu+=Q(s1,n)*fac; radius+=sq_up(2*var*L/n)+7*rng*L/(3*(n-1))
   E[i,jj]=abs(mu-int(i==jj))+radius; Rg[i,jj]=total_range
 e=np.asarray(E,float); w=np.ones(m); best=(max(sum(E[i,j] for j in range(m)) for i in range(m)),[1]*m)
 for _ in range(40):
  w=e@w+1e-12; w/=w.max(); v=[max(1,int(round(x*10**9))) for x in w]; z=max(sum(E[i,j]*v[j] for j in range(m))/v[i] for i in range(m))
  if z<best[0]:best=(z,v)
 c1=max(sum(E[i,j] for i in range(m)) for j in range(m)); cert=min(c1,best[0]); assert cert>=0
 v=best[1]; r1=max(sum(Rg[i,j] for i in range(m)) for j in range(m)); rw=max(sum(Rg[i,j]*v[j] for j in range(m))/v[i] for i in range(m)); bias=max(Q(0),(1-c1)/r1,(1-best[0])/rw); tag="".join("p" if a==1 else "m" for a in sign)+("_boundary" if bd else "_full"); cert_arrays[tag+"_W"]=W; cert_arrays[tag+"_U"]=U; cert_arrays[tag+"_E"]=np.array([[str(v) for v in row] for row in E]); cert_arrays[tag+"_Rg"]=np.array([[str(v) for v in row] for row in Rg]);
 return dict(bias_tv_radius=float(bias),bias_tv_radius_fraction=str(bias),parity=list(sign),dimension=m,restricted_boundary=bd,certified=bool(cert<1),residual_bound=float(cert),residual_fraction=str(cert),one_norm_upper=float(c1),weighted_inf_upper=float(best[0]),similarity_weights=best[1])
results=[test(s,bd) for s in itertools.product([1,-1],repeat=3) for bd in [False,True]]
rank=sum(max(x['dimension'] if x['certified'] else 0 for x in results if x['parity']==list(s)) for s in itertools.product([1,-1],repeat=3))
pts={(i,j) for i in range(-8,9) for j in range(-8,9) if i*i+j*j<=64}; counts=[sum((i+k,j) in pts for i,j in pts) for k in range(17)]; assert counts[0]==len(pts) and counts[-1]==1
res=dict(model='ideal IID categorical sampling assumption; floating ray bias NOT bounded',environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform(),external_solver=False),paths=3*len(R)*n,representatives=R,n=n,seed=seed,ideal_union_failure_upper='1920*4*exp(-13) < 0.05',full_symmetry_nominal_min_sv=float(np.linalg.svd(Hs,compute_uv=False)[-1]),archived_unsym_min_sv=float(np.linalg.svd(H,compute_uv=False)[-1]),certified_rank_lower_conditional=rank,blocks=results,pupil=dict(period_grid=65,radius=8,pupil_points=len(pts),overlap_x=counts,mtf_at_8=str(Q(counts[8],len(pts))),fisher_ratio_at_8=str(Q(counts[8],len(pts))**2)))
np.savez_compressed(P/'r06_certificates.npz',**cert_arrays)
(P/'results_r06.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
