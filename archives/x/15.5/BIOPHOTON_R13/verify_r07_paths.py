#!/usr/bin/env python3
"""Enclosed independent sampling of the homogeneous vacuum RTE. See R07 proof.
IEEE binary64 round-to-nearest, correctly rounded sqrt, independent ideal 52-bit
words assumed for confidence. NumPy PCG64 is reproducible pseudorandom evidence.
No libm log, sin, cos or exp is used in ray classification.
"""
from pathlib import Path
import numpy as np, time, sys, json, platform, os
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); C=b['coords']; ports=b['ports']; dims=np.array([4.,4.,3.]); N=48; M=80
R=[j for j,c in enumerate(C) if c[0]<=c[1]<=1 and c[2]<=1]
pl=np.full((N,3,2),-1,int)
for i,(j,ax,s) in enumerate(ports):pl[j,ax,int(s>0)]=i
n=int(os.environ.get('BIO_N','2000000')); seed=2026120107; rng=np.random.Generator(np.random.PCG64(seed)); chunk=100000
DERR=2.**-26; VERR=2.**-38; GUARD=2.**-40; TINY=2.**-24; LIMIT=1024
# exact dyadic midpoint in (0,1), a continuous U lies within 2^-53.
def uniform(shape):
 return (rng.integers(0,2**52,size=shape,dtype=np.int64).astype(np.float64)+0.5)*2.**-52

def directions(m):
 v=np.zeros((m,3)); bad=np.zeros(m,bool); todo=np.arange(m)
 for _ in range(64):
  if not len(todo): break
  w=2*uniform((len(todo),3))-1; r2=(w*w).sum(axis=1)
  amb=(abs(r2-1)<=GUARD)|(r2<=2.**-16)
  bad[todo[amb]]=True
  ok=(~amb)&(r2<1)
  v[todo[ok]]=w[ok]/np.sqrt(r2[ok,None]); todo=todo[(~amb)&(~ok)]
 bad[todo]=True
 return v,bad

def log_series(t):
 # 16 terms, t <= 1/3, Horner with nonnegative coefficients.
 z=t*t; p=np.full_like(t,1./31)
 for k in range(14,-1,-1): p=1./(2*k+1)+z*p
 return 2*t*p
LN2=float(log_series(np.array([1./3]))[0])
assert abs(LN2-0.6931471805599453)<2.**-45

def lengths(m,scale):
 u=uniform(m); bad=u<TINY; u=np.maximum(u,TINY)
 mant,e=np.frexp(u); a=2*mant; t=(a-1)/(a+1)
 step=scale*(-log_series(t)-(e-1)*LN2)
 return step,bad

hits=np.zeros((3,len(R),M),np.int64); absorbed=np.zeros((3,len(R)),np.int64); escaped=absorbed.copy(); unknown=absorbed.copy(); rejected=absorbed.copy(); reasons=np.zeros((3,len(R),8),np.int64)
t0=time.monotonic()
for band,(scale,pkill) in enumerate(zip([.6,.75,1.],[.048,.03,.02])):
 for k,j in enumerate(R):
  h=hits[band,k]; rs=reasons[band,k]
  for off in range(0,n,chunk):
   pos=np.tile(C[j]+.5,(min(chunk,n-off),1))
   for it in range(LIMIT):
    m=len(pos)
    if not m: break
    E=it*DERR; En=E+DERR
    v,b1=directions(m); step,b2=lengths(m,scale); bad=b1|b2
    rs[0]+=int(b1.sum()); rs[1]+=int((~b1&b2).sum()); pos=pos[~bad]; v=v[~bad]; step=step[~bad]
    d=step[:,None]*v; end=pos+d
    # If any endpoint coordinate may lie on a face, do not classify.
    amb=np.any((abs(end)<=En)|(abs(end-dims)<=En),axis=1)
    rs[2]+=int(amb.sum()); pos=pos[~amb]; v=v[~amb]; d=d[~amb]; end=end[~amb]
    cross=(end<0)|(end>dims); out=cross.any(axis=1)
    q=pos[out]; delta=d[out]; vv=v[out]; cc=cross[out]; face=np.where(delta>0,dims,0.)
    if len(q):
     # True crossing fraction is in (0,1); denominator margin is checked.
     dd=np.where(cc,abs(delta),1.)
     with np.errstate(divide='ignore',invalid='ignore'):
      frac=np.where(cc,(face-q)/np.where(cc,delta,1.),np.inf)
      terr=np.where(cc,2*(E+DERR)/dd+GUARD,0.)
     ax=frac.argmin(axis=1); rows=np.arange(len(q)); ff=frac[rows,ax]; ee=terr[rows,ax]
     ok=np.all((~cc)|(dd>2*DERR),axis=1)
     ok &= np.all((np.arange(3)==ax[:,None])|(~cc)|(frac-terr>ff[:,None]+ee[:,None]+GUARD),axis=1)
     rs[3]+=int((~ok).sum()); q=q[ok]; delta=delta[ok]; vv=vv[ok]; ax=ax[ok]; ff=ff[ok]; ee=ee[ok]; rows=np.arange(len(q))
     xx=q+ff[:,None]*delta; er=E+DERR+ee[:,None]*abs(delta)+GUARD
     # Only the two transverse coordinates determine the patch.
     trans=np.arange(3)!=ax[:,None]; dist=abs(xx-np.rint(xx))
     ok=np.all((~trans)|(dist>er+GUARD),axis=1)
     rs[4]+=int((~ok).sum()); xx=xx[ok]; vv=vv[ok]; ax=ax[ok]; rows=np.arange(len(xx))
     a2=vv[rows,ax]**2; amb=abs(a2-.51)<=2.**-34
     rs[5]+=int(amb.sum()); xx=xx[~amb]; vv=vv[~amb]; ax=ax[~amb]; a2=a2[~amb]; rows=np.arange(len(xx))
     accepted=a2>.51; escaped[band,k]+=len(xx); rejected[band,k]+=int((~accepted).sum())
     xx=xx[accepted]; vv=vv[accepted]; ax=ax[accepted]; rows=np.arange(len(xx)); sg=(vv[rows,ax]>0).astype(int)
     cells=np.floor(np.clip(xx,0.,dims-GUARD)).astype(int); cells[rows,ax]=np.where(sg>0,dims[ax]-1,0).astype(int)
     ids=pl[np.ravel_multi_index(cells.T,(4,4,3)),ax,sg]; assert np.all(ids>=0); h+=np.bincount(ids,minlength=M)
    pos=end[~out]; u=uniform(len(pos)); amb=abs(u-pkill)<=GUARD; rs[6]+=int(amb.sum()); kill=(u<pkill)&(~amb); absorbed[band,k]+=int(kill.sum()); pos=pos[(~amb)&(~kill)]
   rs[7]+=len(pos)
  unknown[band,k]=rs.sum(); assert absorbed[band,k]+escaped[band,k]+unknown[band,k]==n; assert h.sum()+rejected[band,k]==escaped[band,k]
  print(f'band={band} source={j} unknown={unknown[band,k]} reasons={rs.tolist()} elapsed={time.monotonic()-t0:.1f}',flush=True)
  np.savez_compressed(P/'r07_samples.npz',hits=hits,absorbed=absorbed,escaped=escaped,unknown=unknown,rejected=rejected,reasons=reasons,n=n,seed=seed,reps=R)
print(json.dumps(dict(n=n,seed=seed,paths=3*len(R)*n,unknown=unknown.tolist(),reasons=reasons.sum(axis=(0,1)).tolist(),python=sys.version,numpy=np.__version__,platform=platform.platform(),elapsed_seconds=time.monotonic()-t0),indent=2),flush=True)
