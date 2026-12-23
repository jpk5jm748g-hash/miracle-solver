#!/usr/bin/env python3
"""R04 synthetic robust source tests and full angular transport. Run R01/R02 first."""
from pathlib import Path
from fractions import Fraction as Q
import json, math
import numpy as np
from scipy.optimize import linprog
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); old=np.load(P/'r02_arrays.npz'); H0=b['H']; H=H0*1.96; x=b['x']; coords=b['coords']; ports=b['ports']; d,N=H.shape; M=len(ports)
S=10**13; W=10**9
B=old['H_scaled'].astype(object); assert np.array_equal(B,np.rint(H0*S).astype(np.int64))
r02=json.loads((P/'results_r02.json').read_text()); e=Q(r02['certificate']['H_round_error_upper']); E=math.ceil(e*S); assert E==2659
# Exact outward box around the scaled diffusion model with hypothetical 1% relative error.
L=np.maximum(0,49*99*(B-E)); U=49*101*(B+E); DEN=2500*S
assert np.all(L<=U) and max(np.sum(U,axis=0))<DEN
lo=np.asarray(L,float)/DEN; hi=np.asarray(U,float)/DEN
inter=np.flatnonzero(np.all((coords>0)&(coords<np.array([3,3,2])),axis=1)); j=int(x.argmax())
def vertices(js):
    others=[k for k in range(N) if k not in js]; eye=np.eye(N,dtype=int)
    return np.vstack([np.zeros(N,dtype=int),100*eye[others]]),np.vstack([60*eye[js],100*eye[js],np.array([60*eye[i]+40*eye[k] for i in js for k in others])])
def solve(name,null,alt):
    A=np.vstack([np.c_[null@hi.T,-null@lo.T,-np.ones(len(null)),np.zeros(len(null))],np.c_[-alt@lo.T,alt@hi.T,np.ones(len(alt)),np.ones(len(alt))],np.r_[np.ones(2*d),0,0][None,:]])
    z=linprog(np.r_[np.zeros(2*d+1),-1],A_ub=A,b_ub=np.r_[np.zeros(len(null)+len(alt)),1],bounds=[(0,None)]*(2*d)+[(None,None),(None,None)],method='highs'); assert z.success
    wi=np.rint((z.x[:d]-z.x[d:2*d])*W).astype(np.int64).astype(object); wp=np.maximum(wi,0); wm=np.maximum(-wi,0)
    mx=max(int(k) for k in null.astype(object)@(U.T@wp-L.T@wm)); mn=min(int(k) for k in alt.astype(object)@(L.T@wp-U.T@wm)); den=DEN*W; gap=Q(mn-mx,den)
    res=dict(name=name,LP_candidate_gap=float(z.x[-1]),certified_gap=str(gap),gap_float=float(gap),threshold=float(Q(mn+mx,2*den)),null_score_upper=float(Q(mx,den)),alt_score_lower=float(Q(mn,den)),l1=float(Q(sum(abs(int(a)) for a in wi),W)),l2=float(np.linalg.norm(np.asarray(wi,float)/W)),nonzero_weights=int(np.count_nonzero(wi)),closed=bool(gap>0))
    # Smooth linear continuation of inverse Bernoulli rate past p=0.1. On/off blocks of 7+3 frames.
    n=3025; t=90.; r=n*.00015+.005-n/t*np.log1p(-.0018); pmax=-np.expm1(-(100*hi.max()+r)*t/n); pbar=.2; assert pmax<pbar
    lg=n/t/(1-pbar); mg=n/t/(1-pbar)**2
    if gap>0:
        inv=1/(7*n)+1/(3*n); bias=mg/8*res['l1']*inv; c=lg**2*res['l2']**2*inv
        blocks=math.ceil(max(4*bias/float(gap),8*c*math.log(20)/float(gap)**2))
        res.update(pmax=float(pmax),blocks_per_band=blocks,seconds_per_band=blocks*900,total_seconds_all_bands=blocks*2700,one_sided_error_target=.05)
    return res,np.asarray(wi,dtype=np.int64)
null,alt=vertices([j]); r1,w1=solve('specified voxel >=60; arbitrary remainder and total <=100',null,alt)
null2,alt2=vertices(inter.tolist()); r2,w2=solve('four interior voxels collectively >=60; arbitrary remainder and total <=100',null2,alt2)
r3,w3=solve('fixed benchmark alternative vs specified voxel absent, total <=100',null,x.astype(int)[None,:])
# Construct indistinguishable sources in the actual ±1% nominal matrix class.
# Use a smaller 0.99% candidate box, then exact inward intervals to prove overlap.
r=.0099
A=np.vstack([np.c_[(1-r)*H,-(1+r)*H],np.c_[-(1+r)*H,(1-r)*H],np.r_[np.ones(N),np.zeros(N)][None,:],np.r_[np.zeros(N),np.ones(N)][None,:]])
bd=[(0,0) if k==j else (0,None) for k in range(N)]+[(60,None) if k==j else (0,None) for k in range(N)]
z=linprog(np.zeros(2*N),A_ub=A,b_ub=np.r_[np.zeros(2*d),100,100],bounds=bd,method='highs'); assert z.success
V=10**8; uu=np.floor(np.maximum(0,z.x[:N])*V).astype(np.int64).astype(object); vv=np.floor(np.maximum(0,z.x[N:])*V).astype(np.int64).astype(object); vv[j]=60*V
assert uu[j]==0 and vv[j]==60*V and sum(uu)<=100*V and sum(vv)<=100*V
Li=49*99*(B+E); Ui=49*101*(B-E); assert np.all(Li<=Ui)
margin=np.minimum(Ui@uu,Ui@vv)-np.maximum(Li@uu,Li@vv); assert min(margin)>0
ambiguity=dict(certified=True,source_denominator=V,minimum_common_rate_interval_width=float(Q(int(min(margin)),DEN*V)),null_total=float(Q(int(sum(uu)),V)),alternative_total=float(Q(int(sum(vv)),V)),null_voxel_rate=0,alternative_voxel_rate=60)
# Full 48x3 columns of isotropic analog RTE, center point launch, vacuum box.
rng=np.random.default_rng(2026112704); launches=30000; hits=np.zeros((3,M,N),dtype=np.int64); absorbed=np.zeros((3,N),dtype=np.int64); escaped=np.zeros_like(absorbed)
dims=np.array([4,4,3]); lut=np.full((N,3,2),-1,dtype=int)
for i,(v,a,sgn) in enumerate(ports):lut[v,a,int(sgn>0)]=i
for band in range(3):
    ma=b['mu_a'][band]; mt=1/(3*b['D'][band]); assert 0<ma<mt
    for j0,source in enumerate(coords):
        pos=np.tile(source+.5,(launches,1)); active=np.arange(launches)
        while len(active):
            m=len(active); z=rng.uniform(-1,1,m); phi=rng.uniform(0,2*np.pi,m); rr=np.sqrt(1-z*z); v=np.c_[rr*np.cos(phi),rr*np.sin(phi),z]; p=pos[active]
            with np.errstate(divide='ignore',invalid='ignore'): distances=np.where(v>0,(dims-p)/v,-p/v)
            ax=distances.argmin(axis=1); edge=distances[np.arange(m),ax]; step=rng.exponential(1/mt,m); out=step>=edge
            escaped[band,j0]+=out.sum(); sel=np.flatnonzero(out & (np.abs(v[np.arange(m),ax])>=np.sqrt(1-.7**2)))
            if len(sel):
                q=np.clip(np.floor(p[sel]+edge[sel,None]*v[sel]).astype(int),0,dims-1); a=ax[sel]; sg=(v[sel,a]>0).astype(int); q[np.arange(len(q)),a]=np.where(sg>0,dims[a]-1,0); vi=np.ravel_multi_index(q.T,tuple(dims)); ids=lut[vi,a,sg]; assert np.all(ids>=0); hits[band,:,j0]+=np.bincount(ids,minlength=M)
            stay=~out; ids=active[stay]; pos[ids]+=step[stay,None]*v[stay]; kill=rng.random(len(ids))<ma/mt; absorbed[band,j0]+=kill.sum(); active=ids[~kill]
        assert absorbed[band,j0]+escaped[band,j0]==launches
assert np.all(hits.sum(axis=1)<=escaped)
scale=b['weights']*.7*.8; Hr=(hits/launches*scale[:,None,None]).reshape(d,N)
rad=math.sqrt(math.log(2*d*N/.05)/(2*launches)); er=np.repeat(scale,M)[:,None]*rad
absdiff=np.abs(Hr-H); ii,jj=np.unravel_index(np.argmax(absdiff-er),Hr.shape); lowerdiff=max(0,float((absdiff-er)[ii,jj]));
res=dict(provenance='R02 stored benchmark and exact certificate; synthetic only',nominal_model=dict(calibration_relative=.01,NA=.7,entry_radius_unscaled=str(e),witness_rounding_denominator=W,interior_indices=inter.tolist()),witnesses=[r1,r2,r3],ambiguity=ambiguity,transport=dict(launches_per_voxel_band=launches,total=launches*3*N,exact_integer_ledger=True,collection_efficiency_min=float(Hr.sum(0).min()),collection_efficiency_max=float(Hr.sum(0).max()),sigma_min_numeric=float(np.linalg.svd(Hr,compute_uv=False)[-1]),simultaneous_raw_probability_radius=rad,max_entry_difference=float(absdiff.max()),simultaneous_95_spectral_difference_lower=lowerdiff,difference_channel=int(ii),difference_voxel=int(jj),nominal_sigma_certificate=r02['certificate']['sigma_lower']*1.96,numerical_rank=int(np.linalg.matrix_rank(Hr))))
np.savez_compressed(P/'r04_arrays.npz',hits=hits,absorbed=absorbed,escaped=escaped,H_RTE=Hr,witness_1=w1,witness_2=w2,witness_3=w3,ambiguous_null=np.asarray(uu,dtype=np.int64),ambiguous_alt=np.asarray(vv,dtype=np.int64))
(P/'results_r04.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
fig,ax=plt.subplots(figsize=(6.5,3.5)); v=np.arange(N);ax.plot(v,H.sum(0),'o-',ms=3,label='Diffusion nominal');ax.plot(v,Hr.sum(0),'s-',ms=3,label='Analog RTE');ax.set(xlabel='Voxel index',ylabel='Detected fraction of emitted photons',ylim=(0,.6));ax.legend();fig.tight_layout();fig.savefig(P/'figures/r04_transport.pdf');plt.close(fig)
