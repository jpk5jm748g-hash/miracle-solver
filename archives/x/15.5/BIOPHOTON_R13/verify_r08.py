#!/usr/bin/env python3
"""Deterministic integer sub-Markov enclosure of the archived continuous RTE."""
from fractions import Fraction as F
from math import isqrt, ceil
from pathlib import Path
import numpy as np, json, sys, platform, time
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); coords=b['coords']; ports=b['ports']; dims=np.array([4,4,3]); M=80
S=10**9; A=10**12; Q=16; n=2; m=8; half=Q//(2*n); th=Q//(2*m)
assert Q%(2*n)==Q%(2*m)==0 and S*S<2**63
C=np.array(list(np.ndindex(tuple(dims*n))),dtype=np.int64)*(Q//n)+half; X=coords*Q+Q//2
V=F(1,n**3); area=F(1,m*m); R=10**10; ES=10**15; mx=int((dims@dims)*Q*Q)
def rup(k):
    a=k*R*R; z=isqrt(a)//Q; return F(z+int((z*Q)**2<a),R)
def exlow(z):
    assert 0<=z<65536
    v=int((1-z/65536)*ES)
    for _ in range(16): v=v*v//ES
    return F(v,ES)
def tables(t,a):
    tl=np.zeros(mx+1,np.int64); al=tl.copy(); bl=tl.copy()
    for k in range(1,mx+1):
        r=rup(k); g=exlow(t*r)/(4*F(22,7)*r*r)
        tl[k]=int(S*(t-a)*V*g); al[k]=int(S*a*V*g); bl[k]=int(A*area*g/(Q*r))
    return tl,al,bl
def dist(U,uh,W,wh):
    d=np.abs(U[:,None,:]-W[None,:,:]); width=np.asarray(uh)+np.asarray(wh)
    lo=np.maximum(d-width,0); hi=d+width
    return (lo*lo).sum(2), (hi*hi).sum(2),lo,hi
def run(tab,src,h):
    tl,al,bl=tab; _,ks,_,_=dist(src,h,C,half); assert ks.min()>0 and ks.max()<=mx
    T=tl[ks]; loss=al[ks].sum(1); B=np.zeros((len(src),M),np.int64); reject=np.zeros(len(src),np.int64)
    for p,(j,ax,sign) in enumerate(ports):
        ax=int(ax); trans=[k for k in range(3) if k!=ax]; face=np.tile(coords[j]*Q,(m*m,1)); face[:,ax]=dims[ax]*Q if sign>0 else 0
        ij=np.array(list(np.ndindex((m,m))),dtype=np.int64); face[:,trans]+=ij*(Q//m)+th
        fw=np.array([th]*3); fw[ax]=0
        kl,kh,lo,hi=dist(src,h,face,fw); assert kh.min()>0 and kh.max()<=mx
        dl=lo[:,:,ax]; dh=hi[:,:,ax]
        acc=100*dl*dl>=51*kh; rej=100*dh*dh<51*kl
        assert not np.any(acc&rej)
        w=bl[kh]*dl//(A//S)
        B[:,p]=(w*acc).sum(1); reject+=(w*rej).sum(1)
    loss+=reject; assert np.all(T.sum(1)+B.sum(1)+loss<=S)
    return T,B,loss
rows=[]; lows=[]; highs=[]; all_B=[]; all_L=[]; cell_lows=[]; cell_highs=[]; cell_losses=[]; start=time.monotonic()
for band,(t,a) in enumerate([(F(5,3),F(2,25)),(F(4,3),F(1,25)),(F(1),F(1,50))]):
    assert a/t==[F(48,1000),F(3,100),F(2,100)][band]
    tab=tables(t,a); T,B,L=run(tab,C,half); T0,B0,L0=run(tab,X,0)
    G=np.c_[B,L]; U=G.copy()
    for _ in range(16):
        U=G+T@U//S
        assert np.all(U.sum(1)<=S)
    V0=np.c_[B0,L0]+T0@U//S; assert np.all(V0.sum(1)<=S)
    gap=S-V0.sum(1); lo=V0[:,:M]; hi=lo+gap[:,None]; assert np.all(lo<=hi) and np.all(hi<=S)
    detect=lo.sum(1); upper=S-V0[:,M]; assert np.all(detect<=upper)
    lows.append(lo); highs.append(hi); all_B.append(B0); all_L.append(V0[:,M]);
    vc=np.array([U[np.all(C//Q==c,axis=1)].sum(0)//n**3 for c in coords]); assert np.all(vc.sum(1)<=S)
    cg=S-vc.sum(1); cell_lows.append(vc[:,:M]); cell_highs.append(vc[:,:M]+cg[:,None]); cell_losses.append(vc[:,M])
    c=(1-a/t)*(1-F(1,3**ceil(t*F(13,2)))); K=0; z=F(1)
    while z>F(1,10**6): K+=1; z*=c
    rows.append(dict(band_nm=[450,550,650][band],extinction=str(t),absorption=str(a),collisions_for_tail_1e6=K,lower_detect_min=float(detect.min()/S),lower_detect_max=float(detect.max()/S),upper_detect_min=float(upper.min()/S),upper_detect_max=float(upper.max()/S),max_category_gap=float(gap.max()/S),min_category_gap=float(gap.min()/S),ballistic_lower_min=float(B0.sum(1).min()/S),ballistic_lower_max=float(B0.sum(1).max()/S),mean_unknown=float(gap.mean()/S),uniform_voxel_max_category_gap=float(cg.max()/S),uniform_voxel_min_detection_lower=float(vc[:,:M].sum(1).min()/S)))
    print('band',band,'done',rows[-1],flush=True)
np.savez_compressed(P/'r08_deterministic.npz',lo=np.array(lows),hi=np.array(highs),ballistic_lo=np.array(all_B),loss_lo=np.array(all_L),cell_lo=np.array(cell_lows),cell_hi=np.array(cell_highs),cell_loss_lo=np.array(cell_losses),den=S)
cert=np.load(P/'r07_certificates.npz'); scale=[F(28,125),F(49,250),F(7,50)]; Wden=8*10**8
L=np.concatenate([np.asarray(lows[k],object).T*int(scale[k]*500) for k in range(3)])
H=np.concatenate([np.asarray(highs[k],object).T*int(scale[k]*500) for k in range(3)]); Den=S*500
resid=[]
for tag in ['ppp','ppm','pmp','pmm','mpp','mpm','mmp','mmm']:
    W=cert[tag+'_full_W'].astype(object); U=cert[tag+'_full_U'].astype(object); k=U.shape[1]
    Wp=np.maximum(W,0); Wm=np.minimum(W,0); Up=np.maximum(U,0); Um=np.minimum(U,0)
    ML=Wp@L@Up+Wp@H@Um+Wm@H@Up+Wm@L@Um; MH=Wp@H@Up+Wp@L@Um+Wm@L@Up+Wm@H@Um
    Id=np.eye(k,dtype=np.int64).astype(object)*(Den*Wden); E=np.maximum(abs(ML-Id),abs(MH-Id)); bound=F(int(E.sum(1).max()),Den*Wden)
    resid.append(dict(block=tag,inf_residual_upper_fraction=str(bound),inf_residual_upper=float(bound),passed=bool(bound<1)))
lamb=[F(9),F(4),F(2),F(1)]; eta=F(4,5); cap=eta*sum(lamb[:2]); assert cap==F(52,5)
res=dict(method='deterministic integer lower collision and terminal subkernels; through 17 scatterings, no random sampling',environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform(),external_solver=False),grid_cells=len(C),subtiles_per_port=m*m,scale=S,band_results=rows,rank_test=resid,rank_certified_blocks=sum(x['passed'] for x in resid),mode_example=dict(eigenvalues=[str(x) for x in lamb],r=2,qe=str(eta),maximum_detected_rate=str(cap),maximum_fraction=str(cap/sum(lamb))),elapsed_seconds=time.monotonic()-start)
(P/'results_r08.json').write_text(json.dumps(res,indent=2)+'\n'); print(json.dumps(res,indent=2))
