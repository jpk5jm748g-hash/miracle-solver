#!/usr/bin/env python3
"""R05 exact interval certificates and synthetic Fourier reconstruction.
No external solver: NumPy proposes contrast weights; integer/rational checks certify them.
"""
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt, factorial, pi, log, exp, sqrt
import hashlib,json,sys
import numpy as np
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); o=np.load(P/'r02_arrays.npz'); a=np.load(P/'r04_arrays.npz')
B=o['H_scaled'].astype(object); E=2659; S=10**13; W=10**9; H=b['H']*1.96; N=H.shape[1]; M=H.shape[0]; J=16
r02=json.loads((P/'results_r02.json').read_text()); assert Q(r02['certificate']['H_round_error_upper'])<=Q(E,S)
assert np.all(B>E)
assert hashlib.sha256((P/'figures/architecture_original.jpeg').read_bytes()).hexdigest()=='d3392ace989096f76bc6139e826dae3315cad9852b145fc6011ddcb8e154a2e9'
# Verify contrast for every voxel via exact min of vertex-pair affine crossing radii.
# Use the archived candidate for exact reproduction; --regenerate-weights
# permits an independent numerical proposal followed by the same exact checks.
archive=P/'r05_arrays.npz'
if archive.exists() and '--regenerate-weights' not in sys.argv:
    with np.load(archive) as arr: Wi=arr['weights_integer'].copy()
else: Wi=np.rint(np.linalg.pinv(H)*W).astype(np.int64)
assert Wi.shape==(N,M) and np.issubdtype(Wi.dtype,np.integer)
exact=[]; gaps=[]
for j in range(N):
    w=Wi[j].astype(object); wp=np.maximum(w,0); wm=np.maximum(-w,0)
    l=(B-E).T@wp-(B+E).T@wm; u=(B+E).T@wp-(B-E).T@wm
    ls=(B-E).T@wp+(B+E).T@wm; us=(B+E).T@wp+(B-E).T@wm
    others=[i for i in range(N) if i!=j]
    null=[(0,0)]+[(100*int(u[i]),100*int(us[i])) for i in others]
    alt=[(60*int(l[j]),60*int(ls[j])),(100*int(l[j]),100*int(ls[j]))]+[(60*int(l[j])+40*int(l[i]),60*int(ls[j])+40*int(ls[i])) for i in others]
    delta=min(Q(aa-nn,sa+sn) for aa,sa in alt for nn,sn in null if sa+sn>0); assert 0<delta<1
    exact.append(delta)
    dd=Q(3,1000); gap=min(Q(aa-nn)-dd*(sa+sn) for aa,sa in alt for nn,sn in null)*Q(49,25*S*W); gaps.append(gap)
assert gaps[J]>0
u=a['ambiguous_null'].astype(object);v=a['ambiguous_alt'].astype(object)
assert u[J]==0 and v[J]==60*10**8 and sum(u)<=100*10**8 and sum(v)<=100*10**8
U=np.maximum((B+E)@u,(B+E)@v); L=np.minimum((B-E)@u,(B-E)@v)
upper=max(max(Q(int(x-y),int(x+y)) for x,y in zip(U,L)),Q(E,int(B.min())))
assert upper< Q(1,100); assert exact[J]<upper
assert max(np.sum(B+E,axis=0))*49*101<2500*S # all admissible column sums <1
# Point-source ideal directional rank certificate, 650nm, a=1, mu_s=49/50.
# eps and R in mm. e<11/4, D<13/2, exp(-D)>1/1000 verified rationally.
assert Q(11,4)**13<10**6; assert Q(13,2)**2>41
rad=Q(1,10**7); eps=Q(1,10**11); c=Q(49,50); mu_s=c
leak=(mu_s*rad+c*(eps/rad)**2)/(1-c)+eps**2
margin=Q(1,1000)-47*leak; assert margin>0
# Exact interval arithmetic on rational timing objective, shared exposure.
# W2 and conservative channel upper rates are exact; on/off and bands measured sequentially.
w=a['witness_2'].reshape(3,80); n=Q(3025); cic=Q(18,10000); r=n*Q(15,100000)+Q(5,1000)
s=[Q(49*101*100*int(z+E),2500*S) for z in B.max(axis=1)]
weights=[[Q(int(k)**2,W**2) for k in band] for band in w]
groups=[]
for band in range(3):
    if not any(weights[band]): continue
    for on in [True,False]:
        groups.append((band,'on' if on else 'off',[(z,(r+(s[80*band+j] if on else 0))/n) for j,z in enumerate(weights[band]) if z]))
G=10**24
def floorq(x):return Q(x.numerator*G//x.denominator,G)
def ceilq(x):return -floorq(-x)
def enc(x,y):return floorq(x),ceilq(y)
def add(a,b):return enc(a[0]+b[0],a[1]+b[1])
def mul(a,b):
    q=[x*y for x in a for y in b];return enc(min(q),max(q))
def inv(a):assert a[0]>0;return enc(1/a[1],1/a[0])
def scale(a,x):return mul(a,(x,x))
def root(a):
    assert a[0]>=0
    x,y=a;return Q(isqrt(x.numerator*G**2//x.denominator),G),Q(isqrt(y.numerator*G**2//y.denominator)+1,G)
def ex(x):
    assert 0<=x<=1
    term=Q(1); p=term
    for k in range(1,19):term*=x/k;p+=term
    rem=term*x/19/(1-x/20)
    return enc(p,p+rem)
def evalgroup(t,group):
    v=(Q(0),Q(0)); d=v
    for wt,aa in group:
        z=scale(t,aa); e=scale((ex(z[0])[0],ex(z[1])[1]),1/(1-cic));
        v=add(v,scale(add(e,(Q(-1),Q(-1))),wt)); d=add(d,scale(add(mul(e,add(z,(Q(-1),Q(-1)))),(Q(1),Q(1))),wt))
    return scale(mul(v,inv(t)),n),scale(mul(d,inv(mul(t,t))),n)
def cert(t):
    vals=[evalgroup(t,g[2]) for g in groups]; dg=(Q(0),Q(0)); rt=dg
    for v,d in vals:dg=add(dg,mul(d,inv(root(v))));rt=add(rt,root(v))
    return dg,mul(rt,rt),vals
lo=Q('101.970');hi=Q('101.972'); d1,_,_=cert((lo,lo));d2,_,_=cert((hi,hi));assert d1[1]<0<d2[0]
_,obj,vs=cert((lo,hi));_,_,v0=cert((Q(90),Q(90)))
base=(Q(0),Q(0))
for g,(v,_) in zip(groups,v0):base=add(base,scale(v, Q(30,7) if g[1]=='on' else Q(10)))
ratio=mul(base,inv(obj));assert ratio[0]>Q('1.522')
mid=(lo+hi)/2;_,_,vv=cert((mid,mid)); rs=[root(x[0]) for x in vv]; tot=sum((x[0]+x[1])/2 for x in rs); frac=[float((x[0]+x[1])/2/tot) for x in rs]
# Construct an admissible hard pair at 0.3% relative calibration and bound
# ideal zero-background photon counting information for any sequential band schedule.
ld=Q(3,1000); numden=25*S*10**8*1000
u=a["ambiguous_null"].astype(object); v=a["ambiguous_alt"].astype(object)
lu=(B+E)@u*49*997; uu=(B-E)@u*49*1003; lv=(B+E)@v*49*997; uv=(B-E)@v*49*1003
assert np.all(lu<=uu) and np.all(lv<=uv)
pa=np.where(uu<lv,uu,np.where(uv<lu,lu,np.maximum(lu,lv)))
pb=np.where(uu<lv,lv,np.where(uv<lu,uv,np.maximum(lu,lv)))
assert np.all((lu<=pa)&(pa<=uu)&(lv<=pb)&(pb<=uv))
dband=[]
for band in range(3):
    z=Q(0)
    for x1,x2 in zip(pa[80*band:80*(band+1)],pb[80*band:80*(band+1)]):
        x1,x2=Q(int(x1),numden),Q(int(x2),numden)
        lower=root((x1*x2,x1*x2))[0]
        z+=ceilq((x1-x2)**2/(x1+x2+2*lower))
    dband.append(z)
# log(100/19) > 1.66 using the positive atanh series.
ylog=Q(81,119); loglo=2*sum(ylog**(2*k+1)/Q(2*k+1) for k in range(20)); assert loglo>Q(166,100)
need=loglo/max(dband); assert need>3919
# Fourier transform of compact box mixture: analytic test of effective-source inversion.
# Not a claim that the chosen test effective f comes from a nonnegative chemical launch q.
cent=np.array([[.3,-.7,.2],[-.5,.6,-.1]]); widths=np.array([[.5,.7,.4],[.6,.4,.8]]); mass=np.array([.6,.4]); aa=1.
def F(z):
    z=np.asarray(z);out=np.zeros(z.shape[:-1],complex)
    for p,h,m in zip(cent,widths,mass):out+=m*np.exp(-1j*(z@p))*np.prod(np.sinc(z*h/(2*pi)),axis=-1)
    return out
rng=np.random.default_rng(2026112805);fourier=[]
for ntheta in (32,64,128):
    th=np.arange(ntheta)*2*pi/ntheta; wv=np.c_[np.cos(th),np.sin(th),np.zeros(ntheta)]; vv=np.c_[-np.sin(th),np.cos(th),np.zeros(ntheta)]; modes=np.fft.fftfreq(ntheta,1/ntheta); err=0.; noise_ratio=0.
    for rho in (.25,1.,2.,4.,8.,12.):
        rr=sqrt(rho*rho+aa*aa); tau=np.arcsinh(aa/rho)
        for kz in (0.,1.5,3.):
            z=rr*wv+np.array([0,0,kz]); z0=rho*wv+np.array([0,0,kz]);p=F(z+1j*aa*vv);m=F(z-1j*aa*vv); ref=F(z0)
            def recover(p,m):
                cp=np.fft.fft(p);cm=np.fft.fft(m);return np.fft.ifft(np.where(modes>=0,cm,cp)*np.exp(-np.abs(modes)*tau))
            est=recover(p,m);err=max(err,float(np.max(np.abs(est-ref))))
            np1=1e-4*(rng.normal(size=ntheta)+1j*rng.normal(size=ntheta));nm1=1e-4*(rng.normal(size=ntheta)+1j*rng.normal(size=ntheta)); ratio0=np.linalg.norm(recover(p+np1,m+nm1)-est)/sqrt(np.linalg.norm(np1)**2+np.linalg.norm(nm1)**2);noise_ratio=max(noise_ratio,float(ratio0)); assert ratio0<=1+1e-10
    fourier.append(dict(angles=ntheta,max_complex_abs_error=err,max_noise_norm_ratio=noise_ratio))
assert fourier[-1]['max_complex_abs_error']<1e-12
# Escape ceiling with irreversible absorption, no recycling. Model only.
coords=b['coords']+.5; dist=np.min(np.minimum(coords,np.array([4,4,3])-coords),axis=1); cap=(b['weights'][:,None]*np.exp(-b['mu_a'][:,None]*dist)).sum(0)
# Exact two-species Prony example: bin survival roots 1/2, 1/4, amplitudes 3,2.
y=[3*Q(1,2)**k+2*Q(1,4)**k for k in range(4)]; det=y[0]*y[2]-y[1]**2; assert det>0
# y[k+2] = S1*y[k+1] - P1*y[k].
ss=(y[0]*y[3]-y[1]*y[2])/det; pp=(y[1]*y[3]-y[2]**2)/det; assert ss==Q(3,4) and pp==Q(1,8)
np.savez_compressed(P/'r05_arrays.npz',weights_integer=Wi,thresholds_float=np.array(list(map(float,exact))),gap_at_0p003=np.array(list(map(float,gaps))))
def interval(a):return [float(a[0]),float(a[1])]
res=dict(provenance='R04 snapshot verified; all models/synthetic tests; no external solver',calibration=dict(voxel=J,strict_lower_exact=str(exact[J]),strict_lower=float(exact[J]),ambiguity_upper_exact=str(upper),ambiguity_upper=float(upper),gap_at_0p003=float(gaps[J]),uniform_all_voxels_lower=float(min(exact)),uniform_exact=str(min(exact)),uniform_limiting_voxel=int(np.argmin([float(x) for x in exact])),thresholds=[float(x) for x in exact],exact_thresholds=[str(x) for x in exact]),directional_point_rank=dict(wavelength_nm=650,backprojection_tolerance_mm=str(eps),split_radius_mm=str(rad),offdiagonal_bound=str(leak),diagonal_dominance_margin_exact=str(margin),margin=float(margin),ideal_only=True),timing=dict(objective='conservative Fisher inverse contrast variance coefficient, not finite-sample performance',root_bracket_s=[float(lo),float(hi)],derivative_twice_without_factor_lower=interval(d1),derivative_twice_without_factor_upper=interval(d2),opt_coefficient_interval=interval(obj),baseline_coefficient_interval=interval(base),improvement_interval=interval(ratio),active_groups=[dict(wavelength_nm=int(b['wavelength_nm'][g[0]]),mode=g[1],fraction=f) for g,f in zip(groups,frac)]),ideal_hard_pair=dict(calibration_delta=0.003,band_distance_upper=[float(x) for x in dband],certified_necessary_time_s=float(need),necessary_time_lower_exact=str(need),alpha=0.05),fourier_test=fourier,escape_ceiling=dict(ideal_min=float(cap.min()),ideal_max=float(cap.max()),with_assumed_0p56_min=float(.56*cap.min()),with_assumed_0p56_max=float(.56*cap.max())),kinetics_example=dict(bin_counts=list(map(str,y)),hankel_determinant=str(det),root_sum=str(ss),root_product=str(pp)))
(P/'results_r05.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
