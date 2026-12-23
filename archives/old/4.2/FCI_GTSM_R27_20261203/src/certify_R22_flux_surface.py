#!/usr/bin/env python3
"""Rational adaptive cover, finite rank six, clean two-flux surface.
Full block eigensystems only propose dyadic witnesses; inequalities use integers.
"""
from pathlib import Path
from fractions import Fraction as F
import itertools as it, math, json, time
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from certify_R19_interfaces import build
from ed_fci import fermion_sign
ROOT=Path(__file__).resolve().parent.parent
S=2**20
A0,B0,den,st=build(3,3,3);D=len(st);assert den==2 and D==816
ix={s:i for i,s in enumerate(st)}
tr=(((1,0),(0,-1)),((1,1),(-1,-1)));ti=(((0,1),(1,0)),((0,0),(0,0)))
parts=[]
for ax in range(2):
 rows=[];cols=[];rr=[];ii=[]
 for c,s in enumerate(st):
  for x,y,a,b in it.product(range(3),range(3),range(2),range(2)):
   i=2*(3*y+x)+b;j=2*(3*((y+(ax==1))%3)+(x+(ax==0))%3)+a
   z=fermion_sign(s,i,j)
   if z is not None:
    ns,sg=z;rows.append(ix[ns]);cols.append(c);rr.append(sg*tr[ax][a][b]);ii.append(sg*ti[ax][a][b])
 R=coo_matrix((np.array(rr,dtype=np.int64),(rows,cols)),shape=(D,D)).tocsr();I=coo_matrix((np.array(ii,dtype=np.int64),(rows,cols)),shape=(D,D)).tocsr()
 parts.extend([(R+R.T,I-I.T),(-I-I.T,R-R.T)])
parts=[(A0-parts[0][0]-parts[2][0],B0-parts[0][1]-parts[2][1])]+parts

def perm(s,dx=0,dy=0,reflect=False):
 a=[2*(3*((j//6+dy)%3)+((-(j//2)%3 if reflect else (j//2)%3)+dx)%3)+j%2 for j in range(18) if s>>j&1]
 return ix[sum(1<<j for j in a)],(-1)**sum(a[i]>a[j] for i in range(3) for j in range(i+1,3))
for dx,dy in [(1,0),(0,1)]:
 p,f=map(np.array,zip(*(perm(s,dx,dy) for s in st)))
 for A,B in parts:
  for Z in (A,B): assert (Z[p,:][:,p].multiply(f[:,None]).multiply(f[None,:])-Z).nnz==0
# K followed by x reflection: (theta_x,theta_y)->(theta_x,-theta_y).
p,f=map(np.array,zip(*(perm(s,reflect=True) for s in st)))
for j,(A,B) in enumerate(parts):
 sg=-1 if j==4 else 1
 assert (A[p,:][:,p].multiply(f[:,None]).multiply(f[None,:])-sg*A).nnz==0
 assert (-B[p,:][:,p].multiply(f[:,None]).multiply(f[None,:])-sg*B).nnz==0
# spatial inversion + orbital sigma_z: both phases reverse.
p=[];f=[]
for s in st:
 a=[2*(3*(-(j//6)%3)+(-(j//2))%3)+j%2 for j in range(18) if s>>j&1]
 p.append(ix[sum(1<<j for j in a)]);f.append((-1)**(sum(j%2 for j in range(18) if s>>j&1)+sum(a[i]>a[j] for i in range(3) for j in range(i+1,3))))
p=np.array(p);f=np.array(f)
for j,(A,B) in enumerate(parts):
 sg=-1 if j in (2,4) else 1
 for Z in (A,B):assert (Z[p,:][:,p].multiply(f[:,None]).multiply(f[None,:])-sg*Z).nnz==0
seen=set();orbs=[]
for i,s in enumerate(st):
 if i in seen:continue
 o=[(x,y,*perm(s,x,y)) for x,y in it.product(range(3),repeat=2)];seen.update(j for x,y,j,sg in o);orbs.append(o)
assert len(seen)==D

def bound(a,b):
 u=np.abs(a)+np.abs(b);return max(int(u.sum(0).max()),int(u.sum(1).max()))
def comp(p,n,imag=False):
 p=(p-3*imag)%12
 C=[(1,1,1),(1,3,4),(1,1,4),(0,0,1),(-1,1,4),(-1,3,4),(-1,1,1),(-1,3,4),(-1,1,4),(0,0,1),(1,1,4),(1,3,4)]
 sg,a,b=C[p];return sg*math.isqrt(S*S*a//(b*n))
blocks=[]; bases=[]
for kx,ky in it.product(range(3),repeat=2):
 rows=[];cols=[];rr=[];ii=[];n=0
 for o in orbs:
  v={}
  for x,y,j,sg in o:
   p=(-4*kx*x-4*ky*y+(6 if sg<0 else 0))%12
   if j in v and v[j]!=p:break
   v[j]=p
  else:
   for j,p in v.items():rows.append(j);cols.append(n);rr.append(comp(p,len(v)));ii.append(comp(p,len(v),True))
   n+=1
 Wr=coo_matrix((np.array(rr,dtype=np.int64),(rows,cols)),shape=(D,n)).tocsr();Wi=coo_matrix((np.array(ii,dtype=np.int64),(rows,cols)),shape=(D,n)).tocsr()
 cr=[];ci=[];err=F(0)
 for A,B in parts:
  row=int(np.asarray((abs(A)+abs(B)).sum(1)).max());assert 18*row*S*S<2**62
  ar=A@Wr-B@Wi;ai=A@Wi+B@Wr
  br=(Wr.T@ar+Wi.T@ai).toarray();bi=(Wr.T@ai-Wi.T@ar).toarray();assert np.array_equal(br,br.T) and np.array_equal(bi,-bi.T)
  cr.append(np.sign(br)*(np.abs(br)//(2*S)));ci.append(np.sign(bi)*(np.abs(bi)//(2*S)))
  err+=F(row,2)*F(5,S)*(2+F(5,S))+F(2*n,S)
 blocks.append((kx,ky,np.array(cr),np.array(ci),err)); bases.append((Wr+1j*Wi)/S)
assert sum(b[2].shape[1] for b in blocks)==D

def unit(t):return F(1-t*t,1+t*t),F(-2*t,1+t*t)
def verify(t,u):
 a=[F(1),*unit(t),*unit(u)];cs=np.array([int(c*S) for c in a],dtype=np.int64);all_e=[];cert=[]
 for kx,ky,ar,ai,err in blocks:
  n=ar.shape[1];row=sum(bound(r,i) for r,i in zip(ar,ai));assert row*S<2**62
  r=(ar*cs[:,None,None]).sum(0);i=(ai*cs[:,None,None]).sum(0)
  r=np.sign(r)*(np.abs(r)//S);i=np.sign(i)*(np.abs(i)//S)
  assert np.array_equal(r,r.T) and np.array_equal(i,-i.T)
  he=err+F(row,S*S)+F(2*n,S)
  e,v=eigh((r+1j*i)/S,driver='evd',check_finite=False)
  er=np.rint(e*S).astype(np.int64);qr=np.rint(v.real*S).astype(np.int64);qi=np.rint(v.imag*S).astype(np.int64)
  assert int((qr*qr+qi*qi).sum(0).max())<2*S*S and 4*S*S<2**53
  x,y=qr.astype(float),qi.astype(float)
  gr=(x.T@x+y.T@y).astype(np.int64)-np.eye(n,dtype=np.int64)*S*S;gi=(x.T@y-y.T@x).astype(np.int64)
  g=F(bound(gr,gi),S*S);assert g<F(1,2)
  assert (bound(r,i)+int(np.abs(er).max()))*2*S<2**53
  rf,iff=r.astype(float),i.astype(float)
  dr=(rf@x-iff@y).astype(np.int64)-qr*er[None,:];di=(rf@y+iff@x).astype(np.int64)-qi*er[None,:]
  res=F(bound(dr,di),S*S);em=F(int(np.abs(er).max()),S)
  tol=2*g*(em+1)+2*res+2*he;assert tol<F(1,2)
  all_e.extend((F(int(vv),S),tol) for vv in er[:7]);cert.append([kx,ky,str(g),str(res),str(he),str(tol)])
 lo=sorted(x-e for x,e in all_e);hi=sorted(x+e for x,e in all_e)
 return lo[6]-hi[5],cert,hi[5],lo[6]

def run(max_tests=4000):
 # t,u in [0,3/5]; physical half twists <=pi covered since 3*(3/5)^2>1.
 stack=[(F(0),F(3,5),F(0),F(3,5),0)];leaves=[];fail=[];tested=0;start=time.time()
 while stack and tested<max_tests:
  a,b,c,d,dep=stack.pop();t=(a+b)/2;u=(c+d)/2
  gap,cert,eh,el=verify(t,u);tested+=1
  loss=6*((b-a)+(d-c));lower=gap-loss
  if lower>F(1,1000):leaves.append({'box':[str(x) for x in (a,b,c,d)],'center_gap_lower':str(gap),'gap_lower':str(lower),'E6_upper':str(eh),'E7_lower':str(el),'blocks':cert})
  elif dep>=9:
   fail.append({'box':[str(x) for x in (a,b,c,d)],'center_gap_lower':str(gap),'gap_lower':str(lower)})
   if len(fail)>=8:break
  else:stack.extend([(x,y,z,w,dep+1) for x,y in ((a,t),(t,b)) for z,w in ((c,u),(u,d))])
  if tested%100==0:print(tested,'leaves',len(leaves),'remaining',len(stack),'fail',len(fail),'secs',time.time()-start,flush=True)
  if tested%100==0:
   (ROOT/'results/R22_surface_checkpoint.json').write_text(json.dumps({'tested':tested,'leaves':leaves,'fail':fail,'remaining_boxes':[[str(x) for x in z] for z in stack]}))
 out={'status':'PASS' if not stack and not fail else 'INCOMPLETE','tested':tested,'leaves':leaves,'fail':fail,'remaining_boxes':[[str(x) for x in z] for z in stack],'min_gap':str(min(F(x['gap_lower']) for x in leaves)) if leaves else None,'domain':'[0,3/5]^2 rational t,u; theta=6 atan t; two exact reflections','scope':'finite 3x3 N3 rank six phi=0; not thermodynamic FCI'}
 (ROOT/'results/R22_surface.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],tested,len(leaves),out['min_gap'],flush=True)
if __name__=='__main__':run()
