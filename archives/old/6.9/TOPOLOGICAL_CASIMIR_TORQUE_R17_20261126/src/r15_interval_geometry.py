import numpy as np, math, sys,time
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
# IEEE binary64 nextafter arithmetic, no fastmath. Constants exact via outward rounding.
D=lambda x:np.nextafter(x,-np.inf)
U=lambda x:np.nextafter(x,np.inf)
def I(x):
    if isinstance(x,tuple):return x
    x=np.asarray(x,dtype=float);return (D(x),U(x))
def ex(x):x=np.asarray(x,dtype=float);return (x,x)
def add(a,b):a,b=I(a),I(b);return D(a[0]+b[0]),U(a[1]+b[1])
def neg(a):a=I(a);return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    a,b=I(a),I(b);p=[a[i]*b[j] for i in (0,1) for j in (0,1)];return D(np.minimum.reduce(p)),U(np.maximum.reduce(p))
def div(a,b):
    b=I(b);assert np.all(b[0]>0);return mul(a,(D(1/b[1]),U(1/b[0])))
def sq(a):
    a=I(a);lo=np.where((a[0]<=0)&(a[1]>=0),0,np.minimum(a[0]*a[0],a[1]*a[1]));return np.maximum(0,D(lo)),U(np.maximum(a[0]*a[0],a[1]*a[1]))
def sqrt(a):
    a=I(a);assert np.all(a[1]>=0);return np.maximum(0,D(np.sqrt(np.maximum(a[0],0)))),U(np.sqrt(a[1]))
def sumint(a,axis=None):
    a=I(a);N=a[0].size if axis is None else a[0].shape[axis];err=2*N*2.**-52
    lo=np.sum(a[0],axis=axis);hi=np.sum(a[1],axis=axis);s=np.sum(np.maximum(np.abs(a[0]),np.abs(a[1])),axis=axis);pad=U(err*U(s)+N*np.finfo(float).tiny);return D(lo-pad),U(hi+pad)
def rat(q):q=F(q);x=float(q);return (D(x),U(x))
# pi brackets from alternating Machin identity; verify hardcoded decimal enclosure.
def atan(q,N):return sum(((-1)**i)*q**(2*i+1)/F(2*i+1) for i in range(N+1))
pl=16*atan(F(1,5),25)-4*atan(F(1,239),8);ph=16*atan(F(1,5),24)-4*atan(F(1,239),9)
PLO=F(314159265358979323846,10**20);PHI=PLO+F(1,10**20);assert pl>PLO and ph<PHI
@lru_cache(None)
def trig_point(q,cos=False):
    q=q-(q+F(1,2)).__floor__();x=2*q*(PLO+PHI)/2
    pol=sum((-1)**j*x**(2*j+(0 if cos else 1))/factorial(2*j+(0 if cos else 1)) for j in range(20))
    err=F(22,7)**40/factorial(40)+2*abs(q)*(PHI-PLO)
    return D(float(pol-err)),U(float(pol+err))
@lru_cache(None)
def trig_range(q,r,cos=False):
    l0,h0=trig_point(q,cos);l1,h1=trig_point(r,cos);lo=min(l0,l1);hi=max(h0,h1)
    maxq=F(0) if cos else F(1,4);minq=F(1,2) if cos else F(3,4)
    if any(q<=maxq+k<=r for k in range(-2,3)):hi=1.
    if any(q<=minq+k<=r for k in range(-2,3)):lo=-1.
    return lo,hi

def expand(z,axis):return tuple(np.expand_dims(t,axis) for t in z)
def arr(L):return tuple(np.array(x) for x in zip(*L))
def box(q,r):return rat(q)[0],rat(r)[1]
def geomA(Ns,Nr,Np):
    a=[];n=[];w=[];mass=[];mid=[]
    for i in range(Ns):
      s0,s1=F(i,Ns),F(i+1,Ns);cs=trig_range(s0,s1,True);ss=trig_range(s0,s1);c=trig_range(s0/2,s1/2,True);sn=trig_range(s0/2,s1/2)
      nx,ny,nz=mul(c,cs),mul(c,ss),sn
      for j in range(Nr):
       rho=box(F(j,Nr),F(j+1,Nr))
       for k in range(Np):
        cp=trig_range(F(k,Np),F(k+1,Np),True);sp=trig_range(F(k,Np),F(k+1,Np));u=mul(mul(rho,cp),rat(F(3,100)));v=mul(mul(rho,sp),rat(F(3,200)))
        wr=sub(mul(u,c),mul(v,sn));zz=add(mul(u,sn),mul(v,c));rr=add(rat(F(1,2)),wr)
        a.append((mul(rr,cs),mul(rr,ss),zz));n.append((nx,ny,nz));w.append(sqrt(add(1,mul(2,wr))))
        mass.append(rat((F(j+1,Nr)**2-F(j,Nr)**2)/Ns/Np))
        mid.append((i,j,k))
    return [arr([row[j] for row in a]) for j in range(3)],[arr([row[j] for row in n]) for j in range(3)],arr(w),arr(mass),np.array(mid)
def geomB(Nr,Nm,Np):
    b=[];mass=[];mid=[]
    for i in range(Nr):
     rad=mul(rat(F(3,50)),box(F(i,Nr),F(i+1,Nr)))
     for j in range(Nm):
      mu=box(-1+F(2*j,Nm),-1+F(2*(j+1),Nm));st=sqrt(sub(1,sq(mu)))
      for k in range(Np):
       cp=trig_range(F(k,Np),F(k+1,Np),True);sp=trig_range(F(k,Np),F(k+1,Np));b.append((add(2,mul(rad,mu)),mul(mul(rad,st),cp),mul(mul(rad,st),sp)))
       mass.append(rat((F(i+1,Nr)**3-F(i,Nr)**3)/Nm/Np));mid.append((i,j,k))
    return [arr([row[j] for row in b]) for j in range(3)],arr(mass),np.array(mid)
def expneg(x):
    # For u>=0, reduce by 64; u<=1 for modes used. e^u between positive Taylor sum and sum+2/17!.
    assert np.max(x[1])<64 and np.min(x[0])>=0
    u=div(x,64);t=ex(1.);s=ex(1.)
    for k in range(1,17):t=div(mul(t,u),k);s=add(s,t)
    z=div(1,(s[0],U(s[1]+U(float(F(2,factorial(17)))))))
    for _ in range(6):z=sq(z)
    return z

def kernels(A,B,n,sw,mode):
    r=[sub(expand(b,0),expand(a,1)) for a,b in zip(A,B)];rho=sqrt(add(add(sq(r[0]),sq(r[1])),sq(r[2])))
    # intersect with exact separation bounds, avoids box overestimate of min gap
    rho=(np.maximum(rho[0],rat(F(141,100))[0]),np.minimum(rho[1],rat(F(259,100))[1]))
    h=[div(t,rho) for t in r];nn=[expand(t,1) for t in n];hn=add(add(mul(nn[0],h[0]),mul(nn[1],h[1])),mul(nn[2],h[2]))
    # exact SI hbar bracket tighter than R14; use h exact via h/(2 pi)
    # kappa_1=4*pi^2*k_B*T/(h*c)*1e-6
    pi=(rat(PLO)[0],rat(PHI)[1]);kappa=div(mul(mul(4,sq(pi)),rat(F(1380649,10**29)*300*F(1,10**6))),rat(F(662607015,10**42)*299792458))
    x=mul(mul(mode,kappa),rho) if mode else ex(np.zeros_like(rho[0]))
    aa=add(add(1,x),sq(x));bb=add(add(3,mul(3,x)),sq(x));pre=mul(div(expneg(x),mul(sq(rho),rho)),expand(sw,1))
    return tuple(mul(pre,sub(mul(mul(bb,hn),h[k]),mul(aa,nn[k]))) for k in [1,2])
def main():
    na=tuple(map(int,sys.argv[1:4])) if len(sys.argv)>3 else (128,2,8);nb=tuple(map(int,sys.argv[4:7])) if len(sys.argv)>6 else (2,4,8)
    A,n,sw,ma,ia=geomA(*na);B,mb,ib=geomB(*nb);weights=mul(expand(ma,1),expand(mb,0));print('grid',len(ma[0]),len(mb[0]),flush=True)
    for mode in range(5):
        t=time.time();ky,kz=kernels(A,B,n,sw,mode);Y=sumint(mul(weights,sq(ky)));Z=sumint(mul(weights,sq(kz)));Bz=sumint(mul(weights,mul(ky,kz)));print(mode,Y,Z,Bz,'time',time.time()-t,flush=True)
if __name__=='__main__':main()
