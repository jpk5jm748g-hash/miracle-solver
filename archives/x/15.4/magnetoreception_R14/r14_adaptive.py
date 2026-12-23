"""Adaptive nuclear support extension; local ordinary SciPy + inherited integer/rational certificates.
Select degree-4 support by frozen R13 residual energy per added coordinate.
All degree-5 neighbors included, even if zero after cancellation. No physical parameter changes.
"""
import r11_order3 as m, r11_exact_energy as e, r13_full_metric as old
import numpy as np, scipy, json, hashlib, time, sys, itertools
from fractions import Fraction as F
from pathlib import Path
from scipy import sparse as sp
from scipy.sparse.linalg import cg, LinearOperator
orig=m.states

def nuclear_mask(ids):
 a=m.digits(ids); z=np.zeros(len(ids),np.int64)
 for i,j in enumerate(m.N): z+=(a[:,j]!=0).astype(np.int64)*(1<<i)
 return z

def ids_for(mask):
 sites=[j for i,j in enumerate(m.N) if mask>>i&1]
 b=np.array([sum(v*m.STR[i] for i,v in zip(sites,vs)) for vs in itertools.product(*(range(1,m.M[i]) for i in sites))],np.int64)
 return (b[:,None]+e.EID[None,:]).ravel()

def build(H,k,dual):
 ks=[F(6,5),F(9,10)]; kt=[F(7,10),F(11,10)]
 a,i,o,den=m.sparse_generator(H[0],ks[0],kt[0],k,dual); b,_,_,_=m.sparse_generator(H[1],ks[1],kt[1],k,dual)
 return m.blocks([a,b],i,o,den,dual),den

def source(outs,dual):
 p=m.vecP(outs);return np.r_[12*p,9*p] if dual else np.r_[40*p,np.zeros(len(outs),np.int64)]

def calc(th,maxiter,budget,verify=False):
 start=time.time(); H=[];errs=[];man=json.load(open('r9_H_manifest.json'))
 for t in (0,1):
  p=Path(f'r9_H_{th}_{t}.npz');assert hashlib.sha256(p.read_bytes()).hexdigest()==man[p.name];h,err=m.hterms(sp.load_npz(p));H.append(h);errs.append(err)
 ins0=orig(3); outs0=orig(4); d0=len(ins0);d1=len(outs0);prior=np.load(f'r13_candidate_{th}_3.npz');assert np.array_equal(prior['indices'],ins0)
 sectors=nuclear_mask(outs0); score=np.zeros(256); counts=np.bincount(sectors,minlength=256);w=m.spinweight(outs0)/m.d
 path=Path(f'r14_candidate_{th}.npz'); stats=[]
 if verify:
  z=np.load(path); selected=list(map(int,z['selected'])); sols=[z['x'],z['y']]
 else:
  for dual,xx in [(False,prior['x']),(True,prior['y'])]:
   L,den=build(H,3,dual);rr=m.residual(L,xx,source(outs0,dual),den)/(den*m.QGRID);del L
   # Scores are only heuristics; exact residual certificate below is independent of selection.
   ww=np.bincount(sectors,weights=w*(rr[:d1]**2+rr[d1:]**2),minlength=256); score+=ww/max(ww.sum(),1e-300)
  ranked=sorted((i for i in range(256) if i.bit_count()==4), key=lambda i: score[i]/max(counts[i],1),reverse=True)
  selected=[]; total=0
  for i in ranked:
   if total+2*counts[i]<=budget: selected.append(i);total+=2*counts[i]
  print(th,'selected',selected,'added coordinates',total,'score',float(score[selected].sum()),flush=True)
  sols=[]
 # Local generators change nuclear support by at most one site. Keep complete degree <=4,
 # plus every degree-5 superset of selected degree-4 support.
 high5=sorted({i|(1<<j) for i in selected for j in range(8) if not i>>j&1})
 ins=np.sort(np.concatenate([ins0]+[ids_for(i) for i in selected]));outs=np.sort(np.concatenate([outs0]+[ids_for(i) for i in high5]));assert len(np.unique(ins))==len(ins) and len(np.unique(outs))==len(outs)
 n=len(ins);nn=len(outs);m.states=lambda k: ins if k==3 else outs if k==4 else orig(k)
 ix=np.searchsorted(ins,ins0);io=np.searchsorted(outs,ins);assert np.array_equal(ins[ix],ins0) and np.array_equal(outs[io],ins)
 print(th,'retained',2*n,'residual',2*nn,flush=True)
 resids=[]
 for i,dual in enumerate([False,True]):
  L,den=build(H,3,dual);bnum=source(outs,dual)
  if verify: x=sols[i]
  else:
   init=np.zeros(2*n);init[ix]=prior['y' if dual else 'x'][:d0]/m.QGRID;init[n+ix]=prior['y' if dual else 'x'][d0:]/m.QGRID
   A=(-L.astype(float)/den).tocsr();AT=A.T.tocsr(); W=old.weights(outs,dual);rhs=bnum/40
   dd=np.asarray(A.power(2).T@W.diagonal()).ravel();assert np.all(dd>0);scale=1/np.sqrt(dd)
   rr=rhs-A@init;before=float(rr@(W@rr));count=[0]
   def mv(v):return scale*(AT@(W@(A@(scale*v))))
   def cb(v):
    count[0]+=1
    if count[0]%25==0:print(th,dual,count[0],flush=True)
   delta,info=cg(LinearOperator((2*n,2*n),matvec=mv,dtype=float),scale*(AT@(W@rr)),rtol=1e-8,atol=0,maxiter=maxiter,callback=cb)
   x=np.rint((init+scale*delta)*m.QGRID).astype(np.int64);rr=rhs-A@(x/m.QGRID);after=float(rr@(W@rr))
   if after>before:x=np.rint(init*m.QGRID).astype(np.int64);after=before
   print(th,dual,'iterations',count[0],'status',info,'objective',before,after,flush=True);stats.append(dict(dual=dual,iterations=count[0],info=int(info),before=before,after=after));sols.append(x);del A,AT,W,dd,delta
  resids.append(m.residual(L,x,bnum,den));del L
 r,s=resids;x,y=sols;scale=den*m.QGRID;ri=np.r_[r[io],r[nn+io]];w=np.tile(m.spinweight(ins),2);p=m.vecP(ins);fp=np.r_[12*p,9*p]
 base=F(m.scalar(fp,x,w),40*m.QGRID*m.d)+F(m.scalar(y,ri,w),m.QGRID*scale*m.d);nr,ns,cr=e.forms(r,s,outs,scale);c=base+cr/2;rad=m.sqrtup(nr*ns)/2;er=max(errs)/F(7,10);lo=max(F(0),c-rad-er);hi=min(F(1),c+rad+er)
 if not verify:np.savez_compressed(path,indices=ins,selected=selected,x=x,y=y)
 else:assert np.array_equal(z['indices'],ins)
 m.states=orig
 out=dict(theta=th,selected=selected,retained=2*n,residual_dim=2*nn,stats=stats,center=float(c),radius=float(rad),H_error=float(er),interval=[float(lo),float(hi)],interval_exact=[m.enc(lo),m.enc(hi)],nr=m.enc(nr),ns=m.enc(ns),cross=m.enc(cr),candidate_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),elapsed_s=time.time()-start)
 print(th,'certificate',out['interval'],'elapsed',out['elapsed_s'],flush=True);return out
if __name__=='__main__':
 verify='--verify' in sys.argv; it=int(sys.argv[1]) if not verify else 0;budget=int(sys.argv[2]) if not verify else 0
 out=[];file='r14_adaptive_verified.json' if verify else 'r14_adaptive.json'
 for th in (0,90):
  out.append(calc(th,it,budget,verify));Path(file).write_text(json.dumps(dict(results=out),indent=2)+'\n')
 a,b=[list(map(lambda z:F(*z),x['interval_exact'])) for x in out];q=[b[0]-a[1],b[1]-a[0]];data=dict(results=out,contrast=list(map(float,q)),contrast_exact=[m.enc(z) for z in q]);Path(file).write_text(json.dumps(data,indent=2)+'\n');print('contrast',data['contrast'],flush=True)
