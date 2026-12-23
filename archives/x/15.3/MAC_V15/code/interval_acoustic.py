#!/usr/bin/env python3
"""Outward-rounded binary64 certificate for the V1 sinusoidal control class.
No transcendental libm calls. Requires IEEE-754 correctly rounded basic arithmetic.
"""
import numpy as np, math, json
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def down(x): return np.nextafter(x,-np.inf)
def up(x): return np.nextafter(x,np.inf)
def rat(x):
    v=float(x); return (down(v),up(v))
def add(x,y): return down(x[0]+y[0]),up(x[1]+y[1])
def neg(x): return -x[1],-x[0]
def mul(x,y):
    a,b=x;c,d=y
    ac=a*c;ad=a*d;bc=b*c;bd=b*d
    return down(np.minimum(np.minimum(ac,ad),np.minimum(bc,bd))),up(np.maximum(np.maximum(ac,ad),np.maximum(bc,bd)))
def posmul(x,y): return down(x[0]*y[0]),up(x[1]*y[1])
def sq(x):
    a,b=x; return down(np.where((a<=0)&(b>=0),0,np.minimum(a*a,b*b))),up(np.maximum(a*a,b*b))
def widen(x,e): return down(x[0]-e),up(x[1]+e)
def atan_bounds(x,n=24):
    s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n)); r=x**(2*n+1)/F(2*n+1)
    return s,s+r # n even
al,ah=atan_bounds(F(1,5));bl,bh=atan_bounds(F(1,239)); pl,ph=16*al-4*bh,16*ah-4*bl
pi=(rat(pl)[0],rat(ph)[1]); assert pi[0]>3.14159265358979 and pi[1]<3.14159265358980
# polynomial in x^2; Lagrange cos remainder <= (22/7)^30/30! < 1e-16
assert F(22,7)**30/math.factorial(30)<F(1,10**16)
def cosine(x):
    z=sq(x); r=rat(F((-1)**14,math.factorial(28)))
    for j in range(13,-1,-1): r=add(mul(r,z),rat(F((-1)**j,math.factorial(2*j))))
    return widen(r,1e-16)
# for |x|<=1, degree 15 Taylor remainder < 3/16! < 1.5e-13.
assert F(3,math.factorial(16))<F(15,10**14)
coeff=[rat(F(1,math.factorial(j))) for j in range(16)]
def exp_small(x):
    assert np.min(x[0])>=-1 and np.max(x[1])<=1
    r=coeff[-1]
    for c in coeff[-2::-1]: r=add(mul(r,x),c)
    return widen(r,1.5e-13)
# IEEE sum error: for <=801 positive terms, gamma_801 < 1e-12;
# all intermediate physical integral sums < 6, hence 1e-10 padding suffices.
def cumsum(x):
    assert np.min(x[0])>=0
    a,b=np.cumsum(x[0],axis=1),np.cumsum(x[1],axis=1)
    assert b.max()<6
    return widen((a,b),1e-10)
def sumpos(x):
    assert np.min(x[0])>=0
    a,b=np.sum(x[0],axis=1),np.sum(x[1],axis=1)
    assert b.max()<6
    return widen((a,b),1e-10)
T=4; N=400; na=101; nf=180; h=F(T,N); ke=F(3,100); alpha=F(1,5)
# Rational phase t=j*T/(2N), phi=l/nf. Reduce modulo 1 to [-1/2,1/2).
d=math.lcm(2*N,nf); j=np.arange(2*N+1)[None,:]; l=np.arange(nf)[:,None]
num=(j*T*(d//(2*N))+l*(d//nf)+d//2)%d-d//2
frac=(down(num.astype(float)/d),up(num.astype(float)/d))
cos=cosine(mul(mul(rat(F(2)),pi),frac)); assert cos[0].min()>-1.000000001 and cos[1].max()<1.000000001
t=np.arange(N+1,dtype=float); te=mul((t,t),rat(ke*h)); fac=rat(h/6)
weights=np.ones(N+1);weights[1:-1:2]=4;weights[2:-1:2]=2
best_lo=-1; best_hi=-1; winner=None
for i in range(na):
    x=mul(cos,rat(alpha*F(i,na-1))); k=exp_small(x)
    left=(k[0][:,:-1:2],k[1][:,:-1:2]); mid=(k[0][:,1::2],k[1][:,1::2]); right=(k[0][:,2::2],k[1][:,2::2])
    inc=posmul(add(add(left,posmul(mid,rat(F(4)))),right),fac)
    cum=cumsum(inc); K=tuple(np.concatenate([np.zeros((nf,1)),v],axis=1) for v in cum)
    S=exp_small(mul(neg(add(K,te)),rat(F(1,8))))
    for _ in range(3): S=sq(S)
    z=posmul(posmul(S,(weights[None,:],weights[None,:])),rat(h/3)); integ=sumpos(z)
    Y=add(add(rat(F(1)),neg((S[0][:,-1],S[1][:,-1]))),neg(posmul(integ,rat(ke))))
    idx=int(np.argmax(Y[0]));
    if Y[0][idx]>best_lo: best_lo=float(Y[0][idx]);winner=[i,idx]
    best_hi=max(best_hi,float(Y[1].max()))
# exact-arithmetic quadrature: |k^(4)|<1100, |S^(4)|<250 (manuscript proof).
# approximate K >=0 in exact arithmetic; e^-x Lipschitz 1.
qerr=(1+ke*T)*T*h**4*1100/2880+ke*T*h**4*250/180
# conservative interpolation |Y_aa|<0.09, |Y_phiphi|<0.004 (proof in manuscript).
# derive coarse bounds with rationals: e^-mT < .036 (m=.84); u=.246,v=.0492.
m=F(84,100);u=F(246,1000);v=F(492,10000)
Ma=F(36,1000)*(v*T+u*u*T*T)+ke*(v/m**2+2*u*u/m**3)
# phase: up=(kmax-kmin)/w < .42/6.28; vp=2*.2*1.23/6.28.
Mf=ke/m*(2*alpha*F(123,100)/F(628,100)+(F(42,100)/F(628,100))**2)
# use actual rational coarse bounds (not rounded decimal estimates)
ierr=Ma/F(8*(na-1)**2)+Mf*(F(44,7)/nf)**2/8
# outward rounding final endpoints
low=add((best_lo,best_lo),neg(rat(qerr)))[0]; high=add(add((best_hi,best_hi),rat(qerr)),rat(ierr))[1]
res=dict(nodes=na*nf,steps=N,best_grid_lower=best_lo,best_grid_upper=best_hi,winner=dict(amplitude_index=winner[0],phase_index=winner[1]),quadrature_bound=float(qerr),interpolation_bound=float(ierr),global_lower=float(low),global_upper=float(high),width=float(high-low),Maa_bound=float(Ma),Mphiphi_bound=float(Mf),tests='PASS',note='Outward-rounded interval arithmetic for grid approximation; analytic Simpson and interpolation error; IEEE-754 basic arithmetic assumption. No exp/cos library calls.')
assert high>=low and .9568<low<high<.957
(ROOT/'results/interval_acoustic.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
