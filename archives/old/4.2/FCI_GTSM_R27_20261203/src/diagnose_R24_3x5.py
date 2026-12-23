#!/usr/bin/env python3
"""Canonical 3x5 N=5 translation-block sparse ED. Floating diagnostic ONLY."""
import itertools as it,json,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np, scipy
from scipy.sparse import coo_matrix,diags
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
print('CAR coefficients',D,[a.nnz for a in A],flush=True)
orb=[];sgn=[]
for dx,dy in it.product(range(X),range(Y)):
 perm=np.array([2*(((j//2//X+dy)%Y)*X+(j//2%X+dx)%X)+j%2 for j in range(2*M)])
 o=perm[O];sg=np.ones(D,dtype=np.int8)
 for i,j in it.combinations(range(N),2):sg*=1-2*(o[:,i]>o[:,j]).astype(np.int8)
 orb.append(idx(np.sum(1<<o,axis=1)));sgn.append(sg)
orb=np.array(orb);sgn=np.array(sgn);reps=np.flatnonzero(np.min(orb,axis=0)==np.arange(D));R=len(reps)
for z in [diags(di).tocsr()]+A:
 for j in [Y,1]:
  p,sg=orb[j],sgn[j];zz=z[p,:][:,p].multiply(sg[:,None]).multiply(sg[None,:])-z;zz.eliminate_zeros();assert not zz.nnz
result={'scope':'floating sparse eigensolver diagnostic; no certified indexed eigenvalue bounds','dimension':D,'N':N,'Lx':X,'Ly':Y,'numpy':np.__version__,'scipy':scipy.__version__,'orbits':R,'phases':[]}
with threadpool_limits(limits=1):
 blocks=[];dim=0
 for kx,ky in it.product(range(X),range(Y)):
  ph=np.exp(-2j*np.pi*np.array([kx*dx/X+ky*dy/Y for dx,dy in it.product(range(X),range(Y))]))
  B=coo_matrix(((ph[:,None]*sgn[:,reps]).ravel(),(orb[:,reps].ravel(),np.tile(np.arange(R),M))),shape=(D,R)).tocsr();B.sum_duplicates();norm=np.sqrt(np.asarray(abs(B).power(2).sum(axis=0)).ravel());ok=norm>1e-8
  B=B[:,ok]@diags(1/norm[ok]);dim+=B.shape[1]
  blocks.append((kx,ky,B,(B.getH()@diags(di/2)@B).tocsr(),[(B.getH()@a@B).tocsr() for a in A]));print('sector',kx,ky,B.shape[1],flush=True)
 assert dim==D
 for tx,ty in [(0.,0.),(np.pi,0.)]:
  data=[];vs=[]
  for kx,ky,B,base,ab in blocks:
   z=base.copy()
   for a,t in zip(ab,[tx/X,ty/Y]):w=np.exp(-1j*t)*a;z=z+w+w.getH()
   z=(z+z.getH())/2
   rng=np.random.default_rng(711+kx*Y+ky);v0=rng.normal(size=z.shape[0])+1j*rng.normal(size=z.shape[0]);e,v=eigsh(z,k=5,which='SA',v0=v0,tol=1e-10,ncv=35,maxiter=1500);ii=np.argsort(e);e=e[ii];v=v[:,ii];r=np.linalg.norm(z@v-v*e,axis=0)
   for j in range(5):data.append({'energy':float(e[j]),'k':[kx,ky],'residual':float(r[j])});vs.append((float(e[j]),B,v[:,j]))
  data.sort(key=lambda z:z['energy']);vs.sort(key=lambda z:z[0]);Q=np.stack([b@v for _,b,v in vs[:3]],axis=1);a=Q.conj().T@(occ[:,0,None]*Q);rec={'theta':[float(tx),float(ty)],'levels':data[:12],'gap3':data[3]['energy']-data[2]['energy'],'width3':data[2]['energy']-data[0]['energy'],'max_returned_residual':max(z['residual'] for z in data),'n00_nonscalar_norm':float(np.linalg.norm(a-np.trace(a)/3*np.eye(3),2)),'gram_error':float(np.linalg.norm(Q.conj().T@Q-np.eye(3),2))}
  # The four returned lowest candidates are a better-defined diagnostic than selecting three of them.
  Q4=np.stack([b@v for _,b,v in vs[:4]],axis=1);a4=Q4.conj().T@(occ[:,0,None]*Q4)
  rec['quartet_candidate_n00_nonscalar_norm']=float(np.linalg.norm(a4-np.trace(a4)/4*np.eye(4),2))
  if tx==0. and ty==0.:
   # Exact full-Fock residual on the subspace with both nontrivial translation characters.
   # Project the rounded candidate using unnormalized exact integer projectors.
   W=2**40;v=Q4[:,0];xx=np.rint(v.real*W).astype(np.int64);yy=np.rint(v.imag*W).astype(np.int64)
   def nontriv(a,group):
    b=len(group)*a.copy()
    for j in group:
     b[orb[j]]-=sgn[j]*a
    return b
   xx=nontriv(nontriv(xx,list(range(0,M,Y))),list(range(Y)));yy=nontriv(nontriv(yy,list(range(0,M,Y))),list(range(Y)))
   for a in (xx,yy):
    for group in (list(range(0,M,Y)),list(range(Y))):
     b=np.zeros(D,dtype=np.int64)
     for j in group:b[orb[j]]+=sgn[j]*a
     assert not np.any(b)
   H2=diags(di,dtype=np.int64).tocsr().astype(complex)
   for a in A:H2+=2*(a+a.getH())
   ar=H2.real.astype(np.int64).tocsr();ai=H2.imag.astype(np.int64).tocsr();assert not (ar-ar.T).nnz and not (ai+ai.T).nnz
   # A bound on every signed int64 accumulation in sparse matvec.
   row=int(np.asarray((abs(ar)+abs(ai)).sum(1)).max());mx=max(int(abs(xx).max()),int(abs(yy).max()));assert row*mx<2**62
   rx=ar@xx-ai@yy;ry=ar@yy+ai@xx
   # Both symmetry averages vanish exactly; the subspace is invariant.
   # The rounded real/imaginary vector is nonzero; residual certificate uses arbitrary precision.
   E=F(-9942361431,10**9);rad=F(1,10**6)
   nn=sum(int(x)**2 for x in xx)+sum(int(y)**2 for y in yy)
   rr=sum((E.denominator*int(a)-2*E.numerator*int(x))**2 for a,x in zip(rx,xx))+sum((E.denominator*int(a)-2*E.numerator*int(y))**2 for a,y in zip(ry,yy))
   assert nn>0 and F(rr,4*E.denominator**2*nn)<rad*rad
   result['exact_nontrivial_momentum_residual']={'energy_center':str(E),'radius':str(rad),'norm_squared':str(nn),'residual_squared_ratio':str(F(rr,4*E.denominator**2*nn)),'sparse_integer_row_bound':row,'witness_max_integer':mx,'conclusion':'one eigenvalue of multiplicity at least four lies strictly in the interval; no lower-eigenvalue count established'}
   print('exact fourfold eigenvalue witness PASS',result['exact_nontrivial_momentum_residual'],flush=True)
  result['phases'].append(rec);print(json.dumps(rec),flush=True);(Path(__file__).resolve().parent.parent/'results/R24_clean_3x5_diagnostic.json').write_text(json.dumps(result,indent=2)+'\n')
