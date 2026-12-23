"""R13 third-support goal residual minimization in exact full dissipative metric.
Floating CG candidates only; exact integer residual and rational sector inversion certify them.
No fourth/full-space run. Preserves the frozen R11 inputs and candidate files.
"""
import r11_order3 as m
import r11_exact_energy as e
import numpy as np, json, hashlib, time, sys
from scipy import sparse as sp
from scipy.sparse.linalg import cg, LinearOperator
from fractions import Fraction as F
from pathlib import Path

def weights(ids,dual):
 n=len(ids);a=m.digits(ids);base=ids-a[:,m.E[0]]*m.STR[m.E[0]]-a[:,m.E[1]]*m.STR[m.E[1]]; b=np.unique(base)
 ii=np.searchsorted(ids,b[:,None]+e.EID[None,:]); assert np.array_equal(ids[ii],b[:,None]+e.EID[None,:]); ix=np.concatenate([ii,n+ii],axis=1)
 w=m.spinweight(b)/m.d;decay=m.decay20(m.digits(b));R=[];C=[];V=[]
 for v in np.unique(decay):
  mask=decay==v; ind=ix[mask]; den,M=e.kernel(int(v)); G=np.array(M,dtype=float)/float(den)
  if dual:
   pi=np.repeat([3/11,8/11],16); G=pi[:,None]*G*pi[None,:]
  assert np.linalg.eigvalsh(G)[0]>0
  for i,j in zip(*np.nonzero(G)):
   R.append(ind[:,i]);C.append(ind[:,j]);V.append(G[i,j]*w[mask])
 W=sp.coo_matrix((np.concatenate(V),(np.concatenate(R),np.concatenate(C))),shape=(2*n,2*n)).tocsr()
 assert np.max(abs((W-W.T).data),initial=0)<1e-13
 return W

def calc(theta,k=3,maxiter=150):
 Hs=[];errs=[];man=json.load(open('r9_H_manifest.json'));start=time.time()
 for t in (0,1):
  p=Path(f'r9_H_{theta}_{t}.npz');assert hashlib.sha256(p.read_bytes()).hexdigest()==man[p.name];h,err=m.hterms(sp.load_npz(p));Hs.append(h);errs.append(err)
 ks=[F(6,5),F(9,10)];kt=[F(7,10),F(11,10)];data=np.load(f'r11_candidate_{theta}_{k}.npz');ins=m.states(k);outs=m.states(k+1);n=len(ins);nn=len(outs);assert np.array_equal(data['indices'],ins)
 p=m.vecP(ins);po=m.vecP(outs);fp=np.r_[12*p,9*p];bo=np.r_[40*po,np.zeros(nn,np.int64)];fo=np.r_[12*po,9*po]; sols=[];resids=[];stats=[]
 for dual,bnum,old in [(False,bo,data['x']),(True,fo,data['y'])]:
  a,ii,oo,den=m.sparse_generator(Hs[0],ks[0],kt[0],k,dual);b,_,_,_=m.sparse_generator(Hs[1],ks[1],kt[1],k,dual);L=m.blocks([a,b],ii,oo,den,dual);del a,b
  A=(-L.astype(float)/den).tocsr(); AT=A.T.tocsr();W=weights(outs,dual); rhs=bnum/40
  # Diagonal metric approximation used only for preconditioning; W itself is not approximated in objective.
  dd=np.asarray(A.power(2).T@W.diagonal()).ravel();assert np.all(dd>0);scale=1/np.sqrt(dd)
  def mv(v):return scale*(AT@(W@(A@(scale*v))))
  op=LinearOperator((len(old),len(old)),matvec=mv,dtype=float);x0=old/m.QGRID;rr=rhs-A@x0;before=float(rr@(W@rr));count=[0]
  def cb(v):
   count[0]+=1
   if count[0]%50==0:print(theta,dual,'iteration',count[0],flush=True)
  # solve for correction to the old candidate, not from zero
  delta,info=cg(op,scale*(AT@(W@rr)),rtol=1e-8,atol=0,maxiter=maxiter,callback=cb)
  x=np.rint((x0+scale*delta)*m.QGRID).astype(np.int64);after=rhs-A@(x/m.QGRID);val=float(after@(W@after));print(theta,dual,info,count[0],before,val,flush=True)
  if val>before:x=old.copy();val=before
  sols.append(x);resids.append(m.residual(L,x,bnum,den));stats.append(dict(dual=dual,iterations=count[0],info=int(info),before=before,after=val));del L,A,AT,W,op,dd
 x,y=sols;r,s=resids;scale=den*m.QGRID;ii=np.searchsorted(outs,ins);ri=np.r_[r[ii],r[nn+ii]];w=np.tile(m.spinweight(ins),2)
 base=F(m.scalar(fp,x,w),40*m.QGRID*m.d)+F(m.scalar(y,ri,w),m.QGRID*scale*m.d)
 nr,ns,cr=e.forms(r,s,outs,scale);center=base+cr/2;rad=m.sqrtup(nr*ns)/2;err=max(errs)/F(7,10);lo=max(F(0),center-rad-err);hi=min(F(1),center+rad+err)
 path=f'r13_candidate_{theta}_3.npz';np.savez_compressed(path,indices=ins,x=x,y=y)
 res=dict(theta=theta,degree=k,stats=stats,center=float(center),radius=float(rad),H_error=float(err),interval=[float(lo),float(hi)],interval_exact=[m.enc(lo),m.enc(hi)],nr=m.enc(nr),ns=m.enc(ns),cross=m.enc(cr),candidate_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),runtime_s=time.time()-start)
 print(json.dumps(res),flush=True);return res
if __name__=='__main__':
 out=[]
 for th in (0,90):
  out.append(calc(th,maxiter=int(sys.argv[1]) if len(sys.argv)>1 else 150));Path('r13_full_metric.json').write_text(json.dumps({'results':out},indent=2)+'\n')
 a,b=[list(map(lambda v:F(*v),r['interval_exact'])) for r in out];lo=b[0]-a[1];hi=b[1]-a[0];z=dict(results=out,contrast=[float(lo),float(hi)],contrast_exact=[m.enc(lo),m.enc(hi)],numpy=np.__version__);Path('r13_full_metric.json').write_text(json.dumps(z,indent=2)+'\n');print(z['contrast'],flush=True)
