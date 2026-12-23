"""Exact rational early-time moments of the full 3456-dimensional two-state proxy.
Hamiltonians are assembled on declared 2^-14 dyadic grid, with common zero-field
part and separately quantized Zeeman parts. All matrix arithmetic below uses
checked signed int64 Gaussian integers; final inner products use Python ints.
No dense Liouville matrix. Not a certificate of the infinite-time contrast.
"""
import r6_trajectories as r6
import numpy as np
from scipy import sparse as sp
from fractions import Fraction as F
from math import lcm,factorial,isqrt
import argparse,json
D=2**14; W=lcm(D,160); MAX=2**63-1

def csr(x):
    x=x.tocsr();x.sum_duplicates();x.eliminate_zeros();x.sort_indices();return x

def mx(a):return int(max(abs(a.data.min()),abs(a.data.max()))) if a.nnz else 0

def rows(a):
    # Only called on safely bounded products; sum of absolute entries checked first.
    assert mx(a)*int(np.diff(a.indptr).max(initial=0))<=MAX
    return int(np.asarray(abs(a).sum(axis=1)).max(initial=0))

def plus(a,b):
    assert mx(a)+mx(b)<=MAX
    return csr(a+b)

def sc(a,k):
    k=int(k);assert mx(a)*abs(k)<=MAX
    return csr(a*k)

def prod(a,b):
    assert rows(a)*mx(b)<=MAX
    return csr(a@b)

def qpair(A,scale=1):
    A=csr(A);return tuple(csr(sp.csr_matrix((np.rint(x*scale).astype(np.int64),A.indices.copy(),A.indptr.copy()),shape=A.shape)) for x in (A.data.real,A.data.imag))

def add(a,b):return tuple(plus(x,y) for x,y in zip(a,b))
def scale(a,k):return tuple(sc(x,k) for x in a)
def mul(a,b):
    ar,ai=a;br,bi=b
    return (plus(prod(ar,br),sc(prod(ai,bi),-1)),plus(prod(ar,bi),prod(ai,br)))
def anti(a,b):return add(mul(a,b),mul(b,a))
def comm(a,b):return add(mul(a,b),scale(mul(b,a),-1))
def i_times(a):return (sc(a[1],-1),a[0])
def zero(d):return (sp.csr_matrix((d,d),dtype=np.int64),sp.csr_matrix((d,d),dtype=np.int64))
def equal(a,b):return all((x!=y).nnz==0 for x,y in zip(a,b))
def adj(a):return (csr(a[0].T),csr(-a[1].T))
def dot(a,b):
    # Iterate sparse intersections; no int64 multiplication for scalar products.
    s=0
    for x,y in zip(a,b):
        for i in range(x.shape[0]):
            j,k=x.indptr[i],y.indptr[i];j1,k1=x.indptr[i+1],y.indptr[i+1]
            while j<j1 and k<k1:
                a1,b1=x.indices[j],y.indices[k]
                if a1==b1:s+=int(x.data[j])*int(y.data[k]);j+=1;k+=1
                elif a1<b1:j+=1
                else:k+=1
    return s

def bdot(a,b):return sum(dot(x,y) for x,y in zip(a,b))
def hs_upper(blocks,den):
    s=sum(sum(int(v)**2 for v in x.data) for a in blocks for x in a)
    n=isqrt(s);n+=n*n<s
    return F(n,den)
def exact_hdiff(Hq,Hf):
    # Hf target is the exact Hermitian part of the assembled binary64 matrix.
    # Fraction conversion uses binary64's exact rational value.
    n=Hf.shape[0];h=Hf.tocsr();ht=h.getH().tocsr();r,i=Hq;worst=F(0)
    for j in range(n):
        a={int(k):complex(v) for k,v in zip(h.indices[h.indptr[j]:h.indptr[j+1]],h.data[h.indptr[j]:h.indptr[j+1]])}
        b={int(k):complex(v) for k,v in zip(ht.indices[ht.indptr[j]:ht.indptr[j+1]],ht.data[ht.indptr[j]:ht.indptr[j+1]])}
        c={int(k):int(v) for k,v in zip(r.indices[r.indptr[j]:r.indptr[j+1]],r.data[r.indptr[j]:r.indptr[j+1]])}
        e={int(k):int(v) for k,v in zip(i.indices[i.indptr[j]:i.indptr[j+1]],i.data[i.indptr[j]:i.indptr[j+1]])}
        tot=F(0)
        for k in a.keys()|b.keys()|c.keys()|e.keys():
            u,v=a.get(k,0j),b.get(k,0j)
            tot+=abs((F(u.real)+F(v.real))/2-F(c.get(k,0),D))+abs((F(u.imag)+F(v.imag))/2-F(e.get(k,0),D))
        worst=max(worst,tot)
    return worst
def prep(theta):
    direction=r6.r3.direction
    r6.r3.direction=lambda t:np.zeros(3)
    base=r6.build(r6.r3.A,r6.r3.B,0)
    r6.r3.direction=direction
    M=r6.build(r6.r3.A,r6.r3.B,theta);d=M['d'];Z=M['Z'];P=qpair(M['P'],2);Id=qpair(sp.eye(d,format='csr',dtype=complex))
    H0=[qpair(csr((x+x.getH())*.5),D) for x in base['H']]
    V=[qpair(csr(((x-y)+(x-y).getH())*.5),D) for x,y in zip(M['H'],base['H'])]
    assert all(equal(comm(v,P),zero(d)) for v in V)
    H=[add(x,y) for x,y in zip(H0,V)]
    dims=[2]+[int(2*a[1]+1) for a in r6.r3.A]+[2]+[int(2*b[1]+1) for b in r6.r3.B];e2=len(r6.r3.A)+1
    js=[];R=F(0)
    def embed(o,i):return sp.kron(sp.kron(sp.eye(int(np.prod(dims[:i])),format='csr'),sp.csr_matrix(o),format='csr'),sp.eye(int(np.prod(dims[i+1:])),format='csr'),format='csr')
    for j,dim in enumerate(dims):
        if j in [0,e2]:ops=[(np.diag([1,-1]),F(1,10) if j==0 else F(3,20))];R+=ops[0][1]
        elif dim==2:
            ops=[(np.array([[0,1],[1,0]]),F(3,80)),(np.array([[0,-1j],[1j,0]]),F(3,80)),(np.diag([1,-1]),F(3,80))];R+=F(9,80)
        else:
            ops=[(np.array([[0,1,0],[1,0,1],[0,1,0]]),F(3,40)),(np.array([[0,-1j,0],[1j,0,-1j],[0,1j,0]]),F(3,40)),(np.diag([1,0,-1]),F(3,20))];R+=F(3,10)
        for o,c in ops:assert (c*W).denominator==1;js.append((qpair(embed(o,j)),int(c*W)))
    assert R==F(137,80)
    Ks=[12,9];Kt=[7,11];lam=[8,3];K=[add(scale(Id,2*kt),scale(P,ks-kt)) for ks,kt in zip(Ks,Kt)]
    def act(X,dual=False):
        out=[]
        for s,x in enumerate(X):
            y=scale(i_times(comm(H[s],x)),(1 if dual else -1)*(W//D))
            y=add(y,scale(anti(K[s],x),-(W//40)))
            y=add(y,scale(x,-int(R*W)-lam[s]*(W//10)))
            y=add(y,scale(X[1-s],lam[s if dual else 1-s]*(W//10)))
            for o,c in js:y=add(y,scale(mul(mul(o,x),o),c))
            assert equal(y,adj(y));out.append(y)
        return out
    rho=[P,zero(d)];ff=[scale(P,ks) for ks in Ks]
    Lr=act(rho);Lf=act(ff,True);L2r=act(Lr);L2f=act(Lf,True)
    assert bdot(ff,Lr)==bdot(Lf,rho)
    assert bdot(ff,L2r)==bdot(Lf,Lr)==bdot(L2f,rho)
    ns=[bdot(ff,rho),bdot(ff,Lr),bdot(Lf,Lr),bdot(Lf,L2r),bdot(L2f,L2r)]
    vals=[F(n,40*Z*W**j) for j,n in enumerate(ns)]
    row=max(sum(rows(x) for x in h) for h in H)
    bound=2*F(row,D)+F(6,5)+2*R+F(8,5)
    hd=max(exact_hdiff(h,x) for h,x in zip(H,M['H']))
    er=2*hd;Mt=bound+er
    x0,x1,x2=[hs_upper(a,2*Z*W**j) for j,a in enumerate([rho,Lr,L2r])]
    y0,y1,y2=[hs_upper(a,20*W**j) for j,a in enumerate([ff,Lf,L2f])]
    ex=er*(Mt*x0+x1);ey=er*(Mt*y0+y1)
    fourth_error=ey*x2+ex*y2+ex*ey
    def frac(x):return [x.numerator,x.denominator]
    return dict(h_error=frac(hd),fourth_error=frac(fourth_error),fourth_error_float=float(fourth_error),hs_rho=[frac(x) for x in [x0,x1,x2]],hs_F=[frac(y) for y in [y0,y1,y2]],theta=theta,d=d,grid=D,W=W,derivatives=[[x.numerator,x.denominator] for x in vals],float_derivatives=[float(x) for x in vals],Lnorm=[bound.numerator,bound.denominator],nnz_second_rho=[sum(x.nnz for x in a) for a in L2r],nnz_second_effect=[sum(x.nnz for x in a) for a in L2f])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('theta',type=int);a=p.parse_args();out=prep(a.theta);open(f'r8_moments_{a.theta}.json','w').write(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
