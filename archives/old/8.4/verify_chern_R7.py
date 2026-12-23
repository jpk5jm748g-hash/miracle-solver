"""Exact integer/rational certificate of the R6 scalar line's Chern number.
R6 gap certificate is a prerequisite. Floating-point eigensolver proposes vectors only.
No specialized external solver is invoked. Sign convention A=-i<u,du>.
"""
import numpy as np
import scipy, platform, json, sys, time
from pathlib import Path
from scipy.linalg import eigh
from fractions import Fraction as F
from itertools import product
K=int(sys.argv[1]) if len(sys.argv)>1 else 64
N=2; scale=2**15
G=np.array(list(product(range(-N,N+1),repeat=2)),dtype=np.int64)
D=G[None,:,:]-G[:,None,:]
nb=(np.max(abs(D),axis=2)<=1)&(np.sum(abs(D),axis=2)>0)&(D[:,:,0]*D[:,:,1]<=0)
W=np.eye(len(G))-.15*nb
B=np.array([[1.,.5],[0.,np.sqrt(3)/2]])
lo=F(8660254,10**7); hi=F(866025404,10**9)
assert lo**2 < F(3,4)<hi**2
steps=[(1,0),(0,1),(1,-1)]
L=2*N+3 # common Fourier support [-3,3]^2
origin=N+1
# mass action in integer units of 1/20. np.roll is only used after zero padding.
def massact(a):
    z=20*a.copy()
    for dx,dy in steps:
        z[1:L-1,1:L-1] -= 3*(a[1+dx:L-1+dx,1+dy:L-1+dy]+a[1-dx:L-1-dx,1-dy:L-1-dy])
    return z
# exact W action with zero exterior (also works at the seam).
def mw(a):
    p=np.pad(a,((1,1),(1,1),(0,0)))
    z=20*a.copy()
    for dx,dy in steps:
        z-=3*(p[1+dx:1+dx+L,1+dy:1+dy+L]+p[1-dx:1-dx+L,1-dy:1-dy+L])
    return z

def ov(a,bw):
    return (int(np.sum(a[:,:,0]*bw[:,:,0]+a[:,:,1]*bw[:,:,1],dtype=np.int64)),int(np.sum(a[:,:,0]*bw[:,:,1]-a[:,:,1]*bw[:,:,0],dtype=np.int64)))
def cmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def signarg(a):
    x,y=a
    assert x or y
    return 1 if y>0 or (y==0 and x<0) else (-1 if y<0 else 0)
def addarg(a,b):
    # Arg(a)+Arg(b)=Arg(ab)+2*pi*carry, principal (-pi,pi].
    c=cmul(a,b); sa,sb,sc=signarg(a),signarg(b),signarg(c)
    carry=(1 if sa==sb==1 and sc<=0 else -1 if sa==sb==-1 and sc>=0 else 0)
    # both negative cannot sum to 0; both positive can sum to 2pi.
    return c,carry

def energy_coeff(a):
    # integer coefficients for H diagonal and neighbor contributions; exactly bounded.
    r=a[:,:,0]; s=a[:,:,1]; g=np.arange(-origin,L-origin,dtype=np.int64); x,y=np.meshgrid(g,g,indexing='ij')
    w=r*r+s*s
    assert 100*L*L*int(abs(a).max())**2 < 2**63
    sums=tuple(int(np.sum(z,dtype=np.int64)) for z in [w,(2*x+y)*w,(x+2*y)*w,(x*x+x*y+y*y)*w])
    p=np.pad(a,((1,1),(1,1),(0,0))); A=Bb=C=0
    for dx,dy in steps:
        b=p[1+dx:1+dx+L,1+dy:1+dy+L]
        im=r*b[:,:,1]-s*b[:,:,0]
        A+=int(np.sum((x*dy-y*dx)*im));Bb+=dy*int(im.sum());C-=dx*int(im.sum())
    return sums+(A,Bb,C)
def energy_bound(coeff,i,j):
    a,b,c,d,A,Bb,C=coeff
    den=2*K; x=2*i-K;y=2*j-K
    dia=F(d)+F(b*x+c*y,den)+F(a*(x*x+x*y+y*y),den*den)
    off=-F(3,10)*(F(A)+F(Bb*x+C*y,den))
    return dia+off*(hi if off>=0 else lo)

t0=time.time(); V=np.zeros((K+1,K+1,L,L,2),np.int64)
if '--read' in sys.argv:
    cert=np.load('chern_vectors_R7.npz',allow_pickle=False)['vectors']
    assert cert.shape==(K,K,2*N+1,2*N+1,2) and np.issubdtype(cert.dtype,np.signedinteger)
    assert int(cert.min())>=-2**20 and int(cert.max())<=2**20
    V[:K,:K,1:1+2*N+1,1:1+2*N+1,:]=cert
else:
    for i in range(K):
        for j in range(K):
            k=np.array([i/K-.5,j/K-.5]); q=(G+k)@B.T
            det=q[:,0,None]*q[None,:,1]-q[:,1,None]*q[None,:,0]
            H=np.diag(np.sum(q*q,axis=1))+.15j*det*nb
            eig,v=eigh(H,W,subset_by_index=[0,0]); v=v[:,0]
            # fixed phase for reproducibility, not needed for exact proof
            v*=np.exp(-1j*np.angle(v[np.argmax(abs(v))]))
            z=np.rint(scale*np.stack([v.real,v.imag],axis=-1)).astype(np.int64)
            V[i,j,1:1+2*N+1,1:1+2*N+1,:]=z.reshape(2*N+1,2*N+1,2)
    np.savez_compressed('chern_vectors_R7.npz',vectors=V[:K,:K,1:1+2*N+1,1:1+2*N+1,:].astype(np.int32))
assert not np.any(V[:K,:K,0]) and not np.any(V[:K,:K,-1])
assert not np.any(V[:K,:K,:,0]) and not np.any(V[:K,:K,:,-1])
# gauge shifts at upper faces: exp(-i b_j.x); no truncated nonzero entries.
V[K,:K]=np.roll(V[0,:K],-1,axis=1)
V[:K,K]=np.roll(V[:K,0],-1,axis=2)
V[K,K]=np.roll(np.roll(V[0,0],-1,axis=0),-1,axis=1)
mx=int(np.max(abs(V))); assert 100*L*L*mx*mx<2**63
M=np.empty_like(V); norms=np.zeros((K+1,K+1),np.int64)
for i in range(K+1):
 for j in range(K+1):
    M[i,j]=mw(V[i,j]); x,y=ov(V[i,j],M[i,j]);assert x>0 and y==0;norms[i,j]=x
min_c2=F(1);max_e2=F(0); neg_edges=0; carry_total=0; float_sum=0.; fails=0; min_gap=F(100); edge_balance={}
# Each cell is split into positively oriented (a,b,d) and (a,d,c).
# For every k in a cell, anchor trial has negative energy at lambda_H.
lam=F(2401,10000)
for i in range(K):
 for j in range(K):
    a=(i,j);b=(i+1,j);c=(i,j+1);d=(i+1,j+1)
    n=F(int(norms[a]),20)
    coeff=energy_coeff(V[a])
    e=max(energy_bound(coeff,*p) for p in [a,b,c,d])/n
    c2=(lam-e)/lam; min_c2=min(min_c2,c2); min_gap=min(min_gap,lam-e)
    eps2=F(0)
    for p in [b,c,d]:
        z=ov(V[a],M[p]); rat=F(z[0]**2+z[1]**2,int(norms[a])*int(norms[p])); assert 0<=rat<=1
        eps2=max(eps2,1-rat)
    max_e2=max(max_e2,eps2)
    # largest eigenspace of barycentric mixture: squared sine angle <= eps2/(1-eps2)^2.
    # eps2<1/4 ensures eigengap and principal small triangle branch.
    if not (eps2<F(1,4) and c2>eps2/(1-eps2)**2): fails+=1
    for tri in [(a,b,d),(a,d,c)]:
        z=[]
        for p,q in zip(tri,tri[1:]+tri[:1]):
            u=ov(V[p],M[q]); z.append(u)
            pp=(p[0]%K,p[1]%K); qq=(q[0]%K,q[1]%K)
            if (qq,pp) in edge_balance:
                prev=edge_balance.pop((qq,pp)); assert prev==(u[0],-u[1])
            else:
                assert (pp,qq) not in edge_balance;edge_balance[(pp,qq)]=u
        z01,c01=addarg(z[0],z[1]); z012,c012=addarg(z01,z[2]);
        # Arg of the triangle product is strictly within (-pi/2,pi/2).
        assert z012[0]>0
        carry_total+=c01+c012
        neg_edges+=sum(int(x<0 and y==0) for x,y in z)
        float_sum+=np.arctan2(float(z012[1]),float(z012[0]))
 if i%16==0: print('row',i,'fails',fails,'min_c2',float(min_c2),'max_e2',float(max_e2),flush=True)
assert not edge_balance and neg_edges%2==0
C=neg_edges//2-carry_total
result=dict(K=K,triangles=2*K*K,cell_failures=fails,negative_real_directed_edges=neg_edges,branch_carry_sum=carry_total,chern_if_pass=C,exact_edge_cancellation=True,certificate_source="archived integer vectors" if "--read" in sys.argv else "rounded proposals",float_flux_over_2pi=float(float_sum/(2*np.pi)),minimum_projection_probability=float(min_c2),maximum_neighbor_sine_squared=float(max_e2),minimum_rayleigh_gap=float(min_gap),exact_min_projection_probability=str(min_c2),exact_max_neighbor_sine_squared=str(max_e2),versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),elapsed_seconds=time.time()-t0)
print(json.dumps(result,indent=2));open('chern_R7.json','w').write(json.dumps(result,indent=2)+'\n')
assert fails==0 and C==-1
