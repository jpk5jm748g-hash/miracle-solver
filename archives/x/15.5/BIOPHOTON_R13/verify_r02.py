#!/usr/bin/env python3
"""R02: exact integer certificate, dark-nuisance information, and confidence sets.
All measurements simulated; run with OPENBLAS_NUM_THREADS=1.
"""
from pathlib import Path
from fractions import Fraction as Q
import json, math
import numpy as np
from scipy.stats import beta
from scipy.optimize import linprog
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); H=b['H']; x=b['x']; coords=b['coords']; ports=b['ports']; N=len(x); M=len(ports); d=H.shape[0]; eta=Q(7,50)
L=np.zeros((N,N),dtype=np.int64); C=np.zeros((M,N),dtype=np.int64); lookup={tuple(q):i for i,q in enumerate(coords)}
for i,q in enumerate(coords):
    for a in range(3):
        for s in [-1,1]:
            q1=q.copy(); q1[a]+=s
            if tuple(q1) in lookup: L[i,i]+=1;L[i,lookup[tuple(q1)]]-=1
            else: L[i,i]+=2
for j,(i,a,s) in enumerate(ports): C[j,i]=1
# Round numerical candidates; prove all following inequalities over integers/rationals.
S=10**13; U=10**6
B=np.rint(H*S).astype(np.int64).astype(object)
J=np.rint(np.linalg.pinv(H)*U).astype(np.int64).astype(object)
def sqnorm(A):return sum(int(v)**2 for v in A.flat)
def upper_sqrt(q,scale):
    # Smallest integer m with (m/scale)^2 >= q.
    a=q.numerator*scale**2; z=q.denominator; m=math.isqrt(a//z)
    if m*m*z<a:m+=1
    return Q(m,scale)
ks=[Q(2,5),Q(4,25),Q(3,50)]; ws=[Q(2,5),Q(7,20),Q(1,4)]
errors=[]
for j,(k,w) in enumerate(zip(ks,ws)):
    a,z=k.numerator,k.denominator; c=2*eta*w; v,zz=c.numerator,c.denominator
    R=zz*(z*L.astype(object)+a*np.eye(N,dtype=int).astype(object))@B[j*M:(j+1)*M].T-v*z*S*C.T.astype(object)
    errors.append(Q(sqnorm(R),(zz*z*S)**2)/k**2)
h_error=upper_sqrt(sum(errors),10**15)
E=J@B-U*S*np.eye(N,dtype=int).astype(object)
e_round=upper_sqrt(Q(sqnorm(E),(U*S)**2),10**15)
G=J@J.T; Gpow=G.copy()
for _ in range(5):Gpow=Gpow@Gpow # 32nd power
rowmax=max(sum(abs(int(v)) for v in row) for row in Gpow)
pnorm=10800
assert rowmax < (pnorm*U)**64
err=e_round+pnorm*h_error
lower=(1-err)/pnorm
assert err<1 and lower>Q(1,10810)
# Actual rank and exact finite-model robustness bound.
# R01 camera benchmark, fixed total time includes blanks. Optical invariant design constraints.
budget=7200.; c=.0018; dark=.00015; stray=.005; imageNA=.8; pitch=.016
# independent Bernoulli on/off p = 1-exp(-(s+r)*t/n), with r = n*d+stray - n/t log(1-c).
def camera(na,t,f):
    side=int(np.ceil(na/imageNA/pitch-1e-12)); n=side**2
    if (512//side)**2<M:return None
    # all 80 tiles fit on sensor; reference design fixed transmission and PDE.
    h=H*(na/.5)**2
    s=h@x; smax=100*h.max(axis=1)
    r=n*dark+stray-n/t*np.log1p(-c)
    def v(z):return n/t*np.expm1((z+r)*t/n)
    von=v(s); voff=v(0); w=budget/(von/f+voff/(1-f))
    F=h.T@(h*w[:,None]); eig=np.linalg.eigvalsh(F)
    # uniform F lower bound for all x>=0, sum(x)<=100.
    wrob=budget/(v(smax)/f+voff/(1-f)); er=np.linalg.eigvalsh(h.T@(h*wrob[:,None]))[0]
    return dict(na=float(na),frame_s=float(t),on_fraction=float(f),pixels=int(n),side=int(side),rate_background=float(r),min_eig=float(eig[0]),robust_min_eig=float(er),scalar_sd=float(1/np.sqrt((h@ (x/100))@((h@(x/100))*w))),worst_direction_sd=float(1/np.sqrt(eig[0])),max_occupancy=float(np.max((s+r)*t/n)))
# Reference design uses 2500 pixels rather than minimum etendue count at NA 0.5.
def reference():
    n=2500;t=60;f=.5;h=H;s=h@x;r=n*dark+stray-n/t*np.log1p(-c);v=lambda z:n/t*np.expm1((z+r)*t/n)
    w=budget/(v(s)/f+v(0)/(1-f)); wr=budget/(v(100*h.max(axis=1))/f+v(0)/(1-f));e=np.linalg.eigvalsh(h.T@(h*w[:,None]))[0];er=np.linalg.eigvalsh(h.T@(h*wr[:,None]))[0]
    return dict(na=.5,frame_s=t,on_fraction=f,pixels=n,side=50,rate_background=float(r),min_eig=float(e),robust_min_eig=float(er),scalar_sd=float(1/np.sqrt((h@(x/100))@((h@(x/100))*w))),worst_direction_sd=float(1/np.sqrt(e)),max_occupancy=float(np.max((s+r)*t/n)))
# Integer number of frames, equal blank/measurement total within each band.
rows=[]
for na in np.arange(.2,.711,.02):
    for t in [10,20,30,40,60,80,90,100,120,150,180,200,240,300,360,400,450,600]:
        F=int(budget//t)
        for f0 in [.3,.4,.5,.6,.7,.8]:
            f=round(f0*F)/F
            if f<=0 or f>=1:continue
            row=camera(na,t,f)
            if row is not None:rows.append(row)
ref=reference();best=max(rows,key=lambda z:z['robust_min_eig']); scalar=min(rows,key=lambda z:z['scalar_sd'])
# A finite-sample confidence set: independent on/off binomial observations; simultaneous CP via union bound.
# This is an ideal uniform-pixel model with known H intervals and stationary unknown blank.
rng=np.random.default_rng(2026112402)
na=best['na'];t=best['frame_s'];n=best['pixels']; f=best['on_fraction'];frames=int(budget//t);non=round(f*frames)*n;noff=(frames-round(f*frames))*n; h=H*(na/.5)**2;s=h@x;r=best['rate_background'];pon=-np.expm1(-(s+r)*t/n);poff=-np.expm1(-r*t/n)
y=rng.binomial(non,pon);z=rng.binomial(noff,poff,size=d)
alpha=.05; tail=alpha/(4*d)
def cp(y,n):
    lo=np.zeros_like(y,dtype=float);hi=np.ones_like(y,dtype=float);a=y>0;b=y<n
    lo[a]=beta.ppf(tail,y[a],n-y[a]+1);hi[b]=beta.ppf(1-tail,y[b]+1,n-y[b]);return lo,hi
lo,hi=cp(y,non); l0,u0=cp(z,noff); rate=lambda p:-n/t*np.log1p(-p)
low=np.maximum(0,rate(lo)-rate(u0)); high=rate(hi)-rate(l0)
assert np.all(np.isfinite(high));
# Hypothetical deterministic +/- 1% entry calibration, not measured. Source upper bound not required for LP.
rel=.01; hm=h*(1-rel);hp=h*(1+rel); A=np.vstack([hm,-hp]);Bvec=np.r_[high,-low]
def bounds(v):
    a=linprog(v,A_ub=A,b_ub=Bvec,bounds=(0,None),method='highs');z=linprog(-v,A_ub=A,b_ub=Bvec,bounds=(0,None),method='highs');assert a.success and z.success
    return [float(a.fun),float(-z.fun)]
intervals=np.array([bounds(v) for v in np.eye(N)]);tot=bounds(np.ones(N));
# A source-independent task criterion: any two feasible distributions lie within sum of coordinate widths.
# LP solutions are numerical illustrations, not interval-verified certificates.
coverage=bool(np.all(hm@x<=high+1e-12) and np.all(hp@x>=low-1e-12))
assert coverage
# Compare local optimum under same camera model against original design; fixed optical coefficients.
fig,ax=plt.subplots(figsize=(6.3,3.3));
for na0 in [.2,.4,.5,.6,.7]:
    group=[q for q in rows if abs(q['na']-na0)<1e-6]; ts=sorted({q['frame_s'] for q in group}); vs=[max(q['robust_min_eig'] for q in group if q['frame_s']==tt) for tt in ts];ax.plot(ts,vs,'o-',ms=3,label=f'NA {na0:.2f}')
ax.set(xlabel='Frame duration (s)',ylabel='Worst-case Fisher eigenvalue lower bound',xscale='log');ax.legend(ncol=2,fontsize=8);fig.tight_layout();fig.savefig(P/'figures/design_optimization.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(6.5,3.3));idx=np.arange(N);ax.vlines(idx,intervals[:,0],intervals[:,1],label='Simultaneous outer intervals');ax.scatter(idx,x,s=14,label='Synthetic truth');ax.set(xlabel='Voxel index',ylabel='Emission rate (photons/s)');ax.legend();fig.tight_layout();fig.savefig(P/'figures/confidence_intervals.pdf');plt.close(fig)
np.savez_compressed(P/'r02_arrays.npz',H_scaled=np.asarray(np.rint(H*S),dtype=np.int64),P_scaled=np.asarray(J,dtype=np.int64),on=y,off=z,intervals=intervals,rate_lower=low,rate_upper=high)
# Calibration photon budget: bounded-difference vector concentration for independent multinomial outcomes.
# With n per voxel per band, Frobenius radius <= sum band contributions in quadrature; expectation bound + McDiarmid.
# All 144 column-band vectors simultaneously with confidence .95. Norm per vector ≤ w*(1+sqrt(log(144/.05)))/sqrt(n).
# Detector outcomes include loss; weights fixed. Conservative bound, no optimality claim.
calconst=math.sqrt(N*sum(float(w)**2 for w in ws))*(1+math.sqrt(math.log(3*N/.05)))
# Need radius strictly below nominal certificate (half reserved for model error).
calshots=math.ceil((calconst/(float(lower)/2))**2)
res=dict(certificate=dict(H_round_error_upper=str(h_error),rounded_left_residual_upper=str(e_round),left_norm_upper=pnorm,exact_residual_upper=str(err),sigma_lower_exact=str(lower),sigma_lower=float(lower),improvement=float(lower*44025),singular_value_float=float(np.linalg.svd(H,compute_uv=False)[-1])),design=dict(candidates=len(rows),budget_s_per_band=budget,reference=ref,robust_grid_best=best,scalar_grid_best=scalar,info_ratio=best['robust_min_eig']/ref['robust_min_eig']),confidence=dict(alpha=alpha,calibration_relative=rel,on_trials=non,off_trials=noff,source_total_interval=tot,truth_in_outer_set=coverage,peak1_interval=intervals[np.argmax(x)].tolist(),peak2_interval=intervals[np.argsort(x)[-2]].tolist(),max_voxel_width=float(np.max(np.diff(intervals,axis=1))),count_on=int(y.sum()),count_off=int(z.sum())),calibration=dict(conservative_photons_per_voxel_band=calshots,total_photons=calshots*3*N,radius_target=float(lower)/2))
(P/'results_r02.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
