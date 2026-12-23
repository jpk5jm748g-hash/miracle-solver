"""Exact integer tensor bounds + positive-series majorants for 1 mV global optimum.
The numerical inverse is only a candidate; all certification inequalities are rational.
Uses the V7 finite-voltage residual certificate and V9 operator norm certificate.
"""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
from math import ceil
import json,time
import numpy as np
from device_model_v5 import H,N,M,masks,G,sites
P=Path(__file__).parent
S=10**16
# integer center, exact residual in max-entry norm
Gc=(G+G.T)/2
R=np.rint(Gc.real*S).astype(np.int64).astype(object)
J=np.rint(Gc.imag*S).astype(np.int64).astype(object)
H2=np.rint(2*H).astype(object); H2=np.vectorize(int,otypes=[object])(H2)
assert np.array_equal(2*H,H2)
K=7081*np.eye(N,dtype=object)-2500*H2
K=np.vectorize(int,otypes=[object])(K)
ER=5000*S*np.eye(N,dtype=object)-(K@R-5000*J)
EI=-(K@J+5000*R)
eps=F(N*int(max(abs(a)+abs(b) for a,b in zip(ER.flat,EI.flat))),5000*S)
#  ||G||<=1 and ||Ghat-G||<=eps. Independently verify sharper norm.
Q=1681*(K@K)+(1681-2500)*5000**2*np.eye(N,dtype=object)
prev=1
for k in range(N-1):
    pivot=int(Q[k,k]); assert pivot>0
    for i in range(k+1,N):
        for j in range(i,N):
            num=int(Q[i,j])*pivot-int(Q[i,k])*int(Q[k,j]); val,rem=divmod(num,prev);assert rem==0
            Q[i,j]=val;Q[j,i]=val
    prev=pivot
assert Q[-1,-1]>0
print('exact equilibrium inverse residual',float(eps),flush=True)
# Gaussian-integer pair operations, no complex floating arithmetic in coefficients

def mm(A,B):
    a,b=A;c,d=B;return a@c-b@d,a@d+b@c

def adj(A):return A[0].T,-A[1].T

def mul(A,B):
    a,b=A;c,d=B;return a*c-b*d,a*d+b*c

def coefferr(k,r):return 4*r*(k+1)*(k+2)*eps*(1+eps)**(k+1)

def rndup(x,den=10**6):return F(ceil(x*den),den)
# Compute signed multilinear coefficient tensors (symmetrized, site not orbital).
# Error per tensor entry bounded by telescoping k+2 Green factors; at most k+1 trace products.
local=[[ [F(0)]*M for k in range(3)] for p in range(2)]
tot=[[F(0)]*3 for p in range(2)]
T1={}; rows={}
for ip,p in enumerate([2,3]):
    for q in range(4):
        if q==p:continue
        pi,qi=masks[p],masks[q];r=min(len(pi),len(qi))
        A=(R[pi,:],J[pi,:]); B=(R[:,qi],J[:,qi]); D=(R[np.ix_(pi,qi)],J[np.ix_(pi,qi)])
        MM=mm(mm(B,adj(D)),A); X=mm(adj(A),A);Y=mm(B,adj(B))
        aa=8*np.diag(MM[0]).reshape(M,2).sum(1)
        BB=4*(2*mul((R,J),(MM[0].T,MM[1].T))[0]+mul(X,(Y[0].T,Y[1].T))[0]).reshape(M,2,M,2).sum((1,3))
        BB=BB+BB.T
        # first and third Green chains, plus first/second cross term
        ab=(R[:,:,None],J[:,:,None]);bc=(R[None,:,:],J[None,:,:]);ca=(MM[0].T[:,None,:],MM[1].T[:,None,:])
        term=mul(mul(ab,bc),ca)[0]
        term+=mul(mul((X[0][:,:,None],X[1][:,:,None]),bc),(Y[0].T[:,None,:],Y[1].T[:,None,:]))[0]
        CC=8*term.reshape(M,2,M,2,M,2).sum((1,3,5));del term
        CC=sum(CC.transpose(t) for t in permutations(range(3)))
        for k,(arr,den) in enumerate([(aa,S**3),(BB,2*S**4),(CC,6*S**5)],1):
            ee=coefferr(k,r)
            vv=[F(int(z),den)+M**(k-1)*ee for z in np.abs(arr).reshape(M,-1).sum(1)]
            for s in range(M):local[ip][k-1][s]+=vv[s]
            tot[ip][k-1]+=sum(vv)
        T1[p,q]=[(F(int(v),S**3)-coefferr(1,r),F(int(v),S**3)+coefferr(1,r)) for v in aa]
        print('tensor',p,q,'PASS',flush=True)
# Minimal interval operations for b1 site sensitivity.
class I:
    def __init__(self,a,b=None):self.l=F(a);self.h=F(a if b is None else b);assert self.l<=self.h
    def __add__(self,o):o=cast(o);return I(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,o):return self+-cast(o)
    def __rsub__(self,o):return cast(o)+-self
    def __mul__(self,o):o=cast(o);v=[a*b for a in (self.l,self.h) for b in (o.l,o.h)];return I(min(v),max(v))
    __rmul__=__mul__
    def __truediv__(self,o):o=cast(o);assert o.l*o.h>0;return self*I(1/o.h,1/o.l)
    def mag(self):return max(abs(self.l),abs(self.h))
    def minabs(self):assert self.l*self.h>0;return min(abs(self.l),abs(self.h))
def cast(o):return o if isinstance(o,I) else I(o)
Tb=np.empty((4,4),object)
for p in range(4):
    for q in range(4):
        pi,qi=masks[p],masks[q];c=F(4*int(sum(R[a,b]**2+J[a,b]**2 for a in pi for b in qi)),S*S)
        e=4*min(len(pi),len(qi))*eps*(2+eps);Tb[p,q]=I(c-e,c+e)
L=np.array([[-Tb[p,q] if p!=q else sum(Tb[p,r] for r in range(4) if r!=p) for q in range(4)] for p in range(4)],object)
Lff=L[2:,2:]
def solve(z):
    a,b,c,d=Lff.flat;det=a*d-b*c;assert det.l>0;return [(d*z[0]-b*z[1])/det,(a*z[1]-c*z[0])/det]
b=[I(F(1,2)),I(-F(1,2))]+solve([-sum(L[p,q]*F(1-2*q,2) for q in [0,1]) for p in [2,3]])
for p in [2,3]:
    assert sum(Tb[p,q] for q in range(4)).h<4
    assert sum(Tb[p,q] for q in range(4) if q!=p).h<F(16,25)
    assert all((b[p]-b[q]).mag()<F(57,100) for q in range(4) if q!=p)
assert all(v.l>0 and v.h<F(9,5) for v in solve([I(1),I(1)]))
assert b[2].mag()<F(1,10) and b[3].mag()<F(1,10)
W=[]
for s in range(M):
    W.append(solve([-sum((b[p]-b[q])*I(*T1[p,q][s]) for q in range(4) if q!=p) for p in [2,3]]))
weights=[w[0]-w[1] for w in W]; signs=[1 if w.l>0 else -1 if w.h<0 else 0 for w in weights];assert all(signs)
# b1 constant from exact site-summed T1
cvec=solve([sum(F(1,2)*(b[p]*b[p]-b[q]*b[q])*sum(I(*t) for t in T1[p,q]) for q in range(4) if q!=p) for p in [2,3]])
assert max(cvec[i].mag()+sum(w[i].mag() for w in W)/2 for i in range(2))<F(31,100)
# For k>=4 use V9 row Frobenius/Neumann bound: 4(k-1/5)g^k.
g=F(41,50);l=F(9,5);v=F(57,100);c=F(31,100)
a=[F(0)]+[rndup(max(tot[p][k] for p in range(2))) for k in range(3)]
loc=[[F(0)]+[rndup(max(local[p][k][s] for p in range(2))) for k in range(3)] for s in range(M)]
print('row tensor bounds',list(map(float,a)),flush=True)
# Nonnegative series recursions. Truncate to Kord, then bound the tail at r.
Kord=14; a+= [4*(F(k)-F(1,5))*g**k for k in range(4,Kord+1)]
for s in range(M):loc[s]+=a[4:]
z=[F(0)]*(Kord+1);one=z[:];one[0]=F(1);x=z[:];x[1]=F(1)
def add(*aa):return [sum(v[i] for v in aa) for i in range(Kord+1)]
def scale(a,k):return [k*v for v in a]
def prod(a,b):return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(Kord+1)]
def pol(a,w):
    out=z[:]
    for ak in a[::-1]:out=add(prod(out,w),scale(one,ak))
    return out

def calc(B,C=None,al=None,cz=None):
    w=prod(x,add(one,scale(B,2)));T=pol(a,w);vv=add(scale(one,v),scale(B,2))
    if C is None:
        out=scale(prod(vv,T),l);out[1]=c
    else:
        U=add(prod(pol([k*al[k] for k in range(1,Kord+1)],w),w),prod(pol([k*a[k] for k in range(1,Kord+1)],w),scale(prod(x,C),2)))
        out=scale(add(scale(prod(C,T),2),prod(vv,U)),l);out[1]=cz
    return out
B=z[:]
for k in range(1,Kord+1):B[k]=calc(B)[k]
r=F(3,100);BM=F(3,100);CM=F(1,5);t=F(1,100)
def fval(w,ak,der=False):
    # exact closed expression of V9 total series, replace degrees 1--3
    q=g*w;assert q<1;D=q/(1-q)
    if der:
        return 4*(F(4,5)+2*D)*g/(1-q)**2+sum(k*(ak[k]-4*(F(k)-F(1,5))*g**k)*w**(k-1) for k in range(1,4))
    return 4*(F(4,5)*D+D*D)+sum((ak[k]-4*(F(k)-F(1,5))*g**k)*w**k for k in range(1,4))
w=r*(1+2*BM);T=fval(w,a)
assert c*r+l*(v+2*BM)*T-l*v*a[1]*r < BM

def err(C,CM,t):return 2*(sum(C[k]*t**(k-1) for k in range(3,Kord+1,2))+CM/r*(t/r)**Kord)
rows=[]
for s in range(M):
    al=loc[s];cz=rndup(max(y.mag() for y in W[s]));
    assert cz*r+l*(2*CM*T+(v+2*BM)*(w*fval(w,al,True)+2*r*CM*fval(w,a,True)))-l*v*al[1]*r < CM
    C=z[:]
    for k in range(1,Kord+1):C[k]=calc(B,C,al,cz)[k]
    e=err(C,CM,t);margin=F(2,5)*weights[s].minabs();assert e<F(1108,10000)*margin,(s,float(e),float(margin))
    rows.append(dict(site=list(sites[s]),sign=signs[s],weight_lower=str(weights[s].l),weight_upper=str(weights[s].h),local_tensor_bounds=list(map(str,al[1:4])),first_derivative_bound=str(cz),error=str(e),margin=str(margin),error_over_margin=float(e/margin)))
# Both signed optima are drive-only opposite corners by strict transfers.
# Compare their finite-bias exact residual certificates at 1 mV, inherited from V7 and V9.
v7=json.loads((P/'device_certificate_v7.json').read_text());v9=json.loads((P/'certificate_v9.json').read_text())
assert v7['site_gate']==[0 if s<0 else 1 for s in signs]
neg=v7['optimal_finite_even'];pos=v9['opposite_gate_even'];assert F(neg['upper'])<0<F(pos['lower']);assert -F(neg['upper'])>F(pos['upper'])
res={'inverse_residual_bound':str(eps),'row_tensor_bounds':list(map(str,a[1:4])),'degree':Kord,'radius':str(r),'bias':str(t),'max_transfer_error_margin_ratio':max(row['error_over_margin'] for row in rows),'negative_gate_even':neg,'positive_gate_even':pos,'global_optimum':'unique negative V7 corner at t=1/100','rows':rows}
(P/'certificate_v10_gate.json').write_text(json.dumps(res,indent=2)+'\n')
print('V10 EXACT GLOBAL OPTIMUM PASS; max error/margin',res['max_transfer_error_margin_ratio'],'max normalized absolute voltage',-float(F(neg['upper']))/float(t*t),flush=True)
