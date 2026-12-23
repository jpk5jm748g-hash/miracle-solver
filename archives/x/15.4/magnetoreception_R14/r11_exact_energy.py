"""Exact full symmetric dissipative part certificate, on frozen R11 trial arrays.
All candidate coefficients and generator residuals are integers. No external solver.
"""
import r11_order3 as m
import numpy as np, sympy as sy, json, time, hashlib
from fractions import Fraction as F
from scipy import sparse as sp
from pathlib import Path
from functools import lru_cache

ES=list(__import__('itertools').product(range(4),repeat=2))
EID=np.array([i*m.STR[m.E[0]]+j*m.STR[m.E[1]] for i,j in ES],np.int64)
pi=[F(3,11),F(8,11)]
@lru_cache(None)
def kernel(nucdecay):
 # Construct exact A dissipative symmetric part in a fixed nuclear tensor sector.
 D=sy.zeros(32); ks=[F(6,5),F(9,10)];kt=[F(7,10),F(11,10)]
 for s in [0,1]:
  for i,(a,b) in enumerate(ES):
   D[16*s+i,16*s+i]=sy.Rational(int(nucdecay)+4*(a in [1,2])+6*(b in [1,2]),20)+sy.Rational(8 if s==0 else 3,10)
   D[16*(1-s)+i,16*s+i]=-sy.Rational(8 if s==0 else 3,10)
  # A includes +{K,X}/2; identity term and 3 Pauli-pair terms.
  for i in range(16):D[16*s+i,16*s+i]+=sy.Rational(kt[s]+(ks[s]-kt[s])/4)
  for j in (1,2,3):
   for a,b,c in m.trans(m.E,(j,j),'anti'):
    D[16*s+ES.index(b),16*s+ES.index(a)]+=sy.Rational(-(ks[s]-kt[s])*c/8)
 W=sy.diag(*([sy.Rational(11,3)]*16+[sy.Rational(11,8)]*16)); assert W*D==D.T*W
 # Rigorous positivity independently follows from physical reaction and switch forms.
 G=W*D.inv();assert G==G.T
 den=sy.ilcm(*[v.q for v in G]);M=np.array([[int(v*den) for v in row] for row in G.tolist()],dtype=object)
 assert D*D.inv()==sy.eye(32)
 return int(den),M

def forms(r,s,ids,scale):
 n=len(ids);a=m.digits(ids);base=ids-a[:,m.E[0]]*m.STR[m.E[0]]-a[:,m.E[1]]*m.STR[m.E[1]];b=np.unique(base);ii=np.searchsorted(ids,b[:,None]+EID[None,:]);assert np.array_equal(ids[ii],b[:,None]+EID[None,:]);assert len(b)*16==n
 w=m.spinweight(b).astype(object);decay=m.decay20(m.digits(b));rr=np.concatenate([r[ii],r[n+ii]],axis=1).astype(object);ss=np.concatenate([3*s[ii],8*s[n+ii]],axis=1).astype(object)
 nr=F(0);ns=F(0);cross=F(0)
 for v in np.unique(decay):
  mask=decay==v;R=rr[mask];S=ss[mask];w0=w[mask];den,M=kernel(int(v));
  # exact nonzero upper triangular terms, Python bigint dot products
  nr0=0;ns0=0;cr0=0
  for i in range(32):
   wr=w0*R[:,i];ws=w0*S[:,i]
   for j in range(i,32):
    c=M[i,j]
    if not c:continue
    if i==j:
     nr0+=c*np.dot(wr,R[:,j]);ns0+=c*np.dot(ws,S[:,j]);cr0+=c*np.dot(wr,S[:,j])
    else:
     nr0+=2*c*np.dot(wr,R[:,j]);ns0+=2*c*np.dot(ws,S[:,j]);cr0+=c*(np.dot(wr,S[:,j])+np.dot(ws,R[:,j]))
  nr+=F(int(nr0),den*m.d*scale**2);ns+=F(int(ns0),den*m.d*scale**2*121);cross+=F(int(cr0),den*m.d*scale**2*11)
 assert nr>=0 and ns>=0
 return nr,ns,cross

def calc(theta,k):
 Hs=[];errs=[];man=json.load(open('r9_H_manifest.json'))
 for t in (0,1):
  p=Path(f'r9_H_{theta}_{t}.npz');assert hashlib.sha256(p.read_bytes()).hexdigest()==man[p.name];h,e=m.hterms(sp.load_npz(p));Hs.append(h);errs.append(e)
 ks=[F(6,5),F(9,10)];kt=[F(7,10),F(11,10)];n=len(m.states(k));gg=[]
 for dual in [False,True]:
  a,ins,outs,den=m.sparse_generator(Hs[0],ks[0],kt[0],k,dual);b,_,_,_=m.sparse_generator(Hs[1],ks[1],kt[1],k,dual);gg.append(m.blocks([a,b],ins,outs,den,dual))
 p=m.vecP(ins);po=m.vecP(outs);fo=np.r_[12*po,9*po];bo=np.r_[40*po,np.zeros(len(outs),np.int64)];fp=np.r_[12*p,9*p]
 path=f'r11_candidate_{theta}_{k}.npz' if k==3 else f'r10_candidate_{theta}_{k}.npz';data=np.load(path);assert np.array_equal(data['indices'],ins);x,y=data['x'],data['y'];r=m.residual(gg[0],x,bo,den);s=m.residual(gg[1],y,fo,den);del gg
 scale=den*m.QGRID;ii=np.searchsorted(outs,ins);ri=np.r_[r[ii],r[len(outs)+ii]];w=np.tile(m.spinweight(ins),2)
 base=F(m.scalar(fp,x,w),40*m.QGRID*m.d)+F(m.scalar(y,ri,w),m.QGRID*scale*m.d)
 nr,ns,cr=forms(r,s,outs,scale);c=base+cr/2;rad=m.sqrtup(nr*ns)/2;err=max(errs)/F(7,10);lo=max(F(0),c-rad-err);hi=min(F(1),c+rad+err)
 res={'theta':theta,'degree':k,'center':float(c),'radius':float(rad),'H_error':float(err),'interval':[float(lo),float(hi)],'interval_exact':[m.enc(lo),m.enc(hi)],'nr':m.enc(nr),'ns':m.enc(ns),'cross':m.enc(cr),'center_exact':m.enc(c),'radius_exact':m.enc(rad),'candidate_sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest()};print(res,flush=True);return res

def main():
 import argparse
 p=argparse.ArgumentParser();p.add_argument('--degree',type=int,default=3);a=p.parse_args();t=time.time();out=[calc(th,a.degree) for th in (0,90)];l,u=[list(map(lambda q:F(*q),v['interval_exact'])) for v in out];lo=u[0]-l[1];hi=u[1]-l[0];data=dict(results=out,contrast=[float(lo),float(hi)],contrast_exact=[m.enc(lo),m.enc(hi)],runtime_s=time.time()-t,sympy=sy.__version__);Path(f'r11_exact_energy_{a.degree}.json').write_text(json.dumps(data,indent=2)+'\n');print(data,flush=True)
if __name__=='__main__':main()
