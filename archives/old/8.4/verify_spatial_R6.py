import numpy as np
from scipy.linalg import eigh
from itertools import product
import time, json, platform
import scipy
from fractions import Fraction as F
N=2
K=256
# Fixed problem parameters. Integer matrix assembly bounds are below 2**63.
assert (2*10**7)*(2**20)*3*(2*K*(N+1))*8 < 2**63
assert F(8660254,10**7)**2 < F(3,4) < F(866025404,10**9)**2
assert F(3,20)*(1+F(1,4)/2)<F(17,100)
assert F(2,3)*4-F(9,10)*2-F(19,10)*F(1,4)>0
assert F(31,138)<F(144,625)
G=np.array(list(product(range(-N,N+1),repeat=2)),dtype=np.int64); n=len(G)
D=G[:,None,:]-G[None,:,:]; nb=(np.max(abs(D),axis=2)<=1)&(np.sum(abs(D),axis=2)>0)&(D[:,:,0]*D[:,:,1]<=0)
steps=[(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]
def islow(g):return max(abs(g[0]),abs(g[1]))<=N
def nh(g):return [(g[0]+a,g[1]+b) for a,b in steps if islow((g[0]+a,g[1]+b))]
count=np.array([sum(len(nh((i+a,j+b))) for a,b in steps if not islow((i+a,j+b))) for i,j in G],np.int64)
A_SCALE=2**20; V_SCALE=2**15; dd=2*K; ids=np.arange(n)
# tail <= 3*(17/100)^2 sum degrees = 867/10000 * count.
# for each matrix, diagonal cell displacement = 2*(abs(x)+abs(y))/K + 1/K^2 + 0.9/K
# robust signed exact rational matrix approximations; 3n/A_SCALE error buffer.
def matrix(i,j,upper):
 x=dd*G[:,0]+2*i+1-K; y=dd*G[:,1]+2*j+1-K
 lnum,lden=(144,625) if upper else (2401,10000)
 real=np.where(nb, (A_SCALE*3*lnum)//(20*lden), 0).astype(np.int64)
 # use upper rounding for variation, tail
 q2=x*x+x*y+y*y
 base=(q2*A_SCALE)//dd**2 - (lnum*A_SCALE)//lden
 v=(A_SCALE*(20*(abs(x)+abs(y))+20+18*K)+20*K*K-1)//(20*K*K) # 2*(abs(x)+abs(y))/(2K*K)= (absx+absy)/K^2
 tail=(A_SCALE*867*count+9999)//10000
 real[ids,ids]=base+v+3*n if upper else base-v-tail-3*n
 # det(q_i,q_j)=(x_i*(G_jy-G_iy) - y_i*(G_jx-G_ix))/(2K)
 det=-x[:,None]*D[:,:,1]+y[:,None]*D[:,:,0]
 z=(A_SCALE*3*8660254*abs(det))//(20*10000000*dd)
 imag=np.where(nb,np.sign(det)*z,0).astype(np.int64)
 return real,imag

def cert(R,I):
 # all int64 intermediates bounded by explicit global check
 assert 4*n*n*(2*V_SCALE+2)**2<2**63
 ev,V=eigh((R+1j*I)/A_SCALE)
 X=np.rint(V.real*V_SCALE).astype(np.int64); Y=np.rint(V.imag*V_SCALE).astype(np.int64)
 assert max(abs(X).max(),abs(Y).max())<=V_SCALE+1
 vmax=int((abs(X)+abs(Y)).max()); vcol=int((abs(X)+abs(Y)).sum(axis=0).max()); arow=int((abs(R)+abs(I)).sum(axis=1).max())
 if arow*vmax*vcol>=2**63 or arow*vmax>=2**63: raise ArithmeticError('overflow bound')
 gr=X.T@X+Y.T@Y; gi=X.T@Y-Y.T@X
 grmargin=2*np.diag(gr)-(abs(gr)+abs(gi)).sum(axis=1)
 if np.min(grmargin)<=0: return None,0
 RX=R@X-I@Y; RY=R@Y+I@X
 br=X.T@RX+Y.T@RY; bi=X.T@RY-Y.T@RX
 assert 4*n*int(max(abs(br).max(),abs(bi).max()))<2**63
 assert np.array_equal(br,br.T) and np.array_equal(bi,-bi.T)
 diag=np.diag(br); radii=(abs(br)+abs(bi)).sum(axis=1)-abs(diag)
 m=abs(diag)-radii
 if np.min(m)<=0:return None,float(np.min(m)/(A_SCALE*V_SCALE**2))
 return int(np.sum(diag<0)),float(np.min(m)/(A_SCALE*V_SCALE**2))
start=time.time(); counts=[0,0]; fail=[]; margins=[100.,100.]; rows=[]
for i in range(K):
 for j in range(K):
  # inversion k->-k preserves all spectra by C2, square region; only half needed
  if (i,j)>(K-1-i,K-1-j):continue
  for k,upper in enumerate([True,False]):
   R,I=matrix(i,j,upper); a,m=cert(R,I);margins[k]=min(margins[k],m)
   if a==1:counts[k]+=1
   else:fail.append((i,j,k,a,m))
 if i%32==0: print(i,counts,len(fail),margins,flush=True)
assert counts==[K*K//2]*2 and not fail
result=dict(method='exact int64 congruence, cellwise form bound and analytic infinite Fourier tail; floating eigensolver only proposes basis',python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,N=N,K=K,full_cells=K*K,independent_cells=K*K//2,inertias=sum(counts),counts=counts,failures=fail,minimum_display_margins=margins,elapsed_seconds=time.time()-start,frequency_gap=['0.48','0.49'],rotation_trial='31/138 < 144/625')
print(json.dumps(result,indent=2));open('spatial_R6.json','w').write(json.dumps(result,indent=2)+'\n')
