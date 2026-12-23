#!/usr/bin/env python3
"""Deterministic worst-corner collision integration, with archived R08 interval intersection."""
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path
import numpy as np, json, time, sys, platform
P=Path(__file__).resolve().parent
b=np.load(P/'benchmark.npz'); coords=b['coords']; ports=b['ports']; dims=np.array([4,4,3]); M=80
S=10**9; A=10**12; R=10**10; ES=10**15; assert S*S<2**63

def exp_lo(z):
    v=int((1-z/65536)*ES);assert v>=0
    for _ in range(16):v=v*v//ES
    return F(v,ES)
def exp_hi(z):
    u=v=F(1)
    for j in range(1,21):u=u*z/j;v+=u
    return 1/v

def run(n,m,sub,steps):
    Q=lcm(2*n*sub,2*m); h=Q//(2*n); u=Q//(2*n*sub); th=Q//(2*m)
    C=np.array(list(np.ndindex(tuple(dims*n))),np.int64)*(Q//n)+h; X=coords*Q+Q//2
    offsets=np.array(list(np.ndindex((sub,)*3)),np.int64)*(2*u)+u-h
    N=len(C); mx=int((dims@dims)*Q*Q)
    def geom(src,half):
        d=np.sort(np.abs(src[:,None,:]-C[None,:,:])+half,axis=-1)
        base=Q*5; key=(d[:,:,0]*base+d[:,:,1])*base+d[:,:,2];unique,inv=np.unique(key,return_inverse=True)
        ds=np.array([unique//base**2,unique//base%base,unique%base]).T
        assert np.array_equal(ds[inv].reshape(d.shape),d)
        dd=np.abs(ds[:,None,:]-offsets)+u; ks=(dd*dd).sum(2); assert ks.min()>0 and ks.max()<=mx
        return inv.reshape(key.shape),ds,ks
    gg=geom(C,h); g0=geom(X,0)
    def tables(t):
        T=np.zeros(mx+1,np.int64); B=T.copy(); V=F(1,(n*sub)**3); area=F(1,m*m)
        for k in range(1,mx+1):
            z=isqrt(k*R*R)//Q; r=F(z+int((z*Q)**2<k*R*R),R); g=exp_lo(t*r)/(4*F(22,7)*r*r)
            T[k]=int(S*t*V*g); B[k]=int(A*area*g/(Q*r))
        return T,B
    def collision(g,T,t,a):
        inv,ds,ks=g; val=T[ks].sum(1)
        for i,dd in enumerate(ds):
            if np.all(dd<=h):
                rr=[2*h if z==h else h-int(z) for z in dd]; octants=2**int(np.count_nonzero(dd==h))
                rad=F(min(rr),Q); val[i]=max(int(val[i]),int(S*(1-exp_hi(t*rad))/octants))
        mass=val[inv];assert np.all(mass.sum(1)<=S)
        f=a/t; return mass*(f.denominator-f.numerator)//f.denominator,(mass*f.numerator//f.denominator).sum(1)
    def terminal(src,half,B,L):
        out=np.zeros((len(src),M),np.int64); reject=np.zeros(len(src),np.int64);ij=np.array(list(np.ndindex((m,m))),np.int64)
        for p,(j,ax,sign) in enumerate(ports):
            ax=int(ax); trans=[k for k in range(3) if k!=ax]; face=np.tile(coords[j]*Q,(m*m,1)); face[:,ax]=dims[ax]*Q if sign>0 else 0;face[:,trans]+=ij*(Q//m)+th
            fw=np.full(3,th);fw[ax]=0
            for i in range(0,len(src),256):
                d=np.abs(src[i:i+256,None,:]-face[None,:,:]);width=half+fw;lo=np.maximum(d-width,0);hi=d+width;kl=(lo*lo).sum(2);kh=(hi*hi).sum(2);dl=lo[:,:,ax];dh=hi[:,:,ax];acc=100*dl*dl>=51*kh;rej=100*dh*dh<51*kl
                assert not np.any(acc&rej);w=B[kh]*dl//(A//S);out[i:i+256,p]=(w*acc).sum(1);reject[i:i+256]+=(w*rej).sum(1)
        return np.c_[out,L+reject]
    rows=[]; result={};start=time.monotonic()
    for band,(t,a) in enumerate([(F(5,3),F(2,25)),(F(4,3),F(1,25)),(F(1),F(1,50))]):
        tab,bt=tables(t);T,L=collision(gg,tab,t,a);T0,L0=collision(g0,tab,t,a);G=terminal(C,h,bt,L);G0=terminal(X,0,bt,L0)
        assert np.all(T.sum(1)+G.sum(1)<=S) and np.all(T0.sum(1)+G0.sum(1)<=S)
        U=G.copy()
        for k in range(steps):
            V=G+T@U//S;assert np.all(V>=U) and np.all(V.sum(1)<=S)
            if np.array_equal(V,U):break
            U=V
        v=G0+T0@U//S;vc=np.array([U[np.all(C//Q==c,axis=1)].sum(0)//n**3 for c in coords]);assert np.all(v.sum(1)<=S) and np.all(vc.sum(1)<=S)
        gap=S-v.sum(1);cg=S-vc.sum(1);row=dict(band_nm=[450,550,650][band],cells=N,sub=sub,face_subtiles=m*m,steps=k+1,max_point_gap_num=int(gap.max()),max_cell_gap_num=int(cg.max()),min_point_detect_num=int(v[:,:M].sum(1).min()),max_point_detect_num=int(v[:,:M].sum(1).max()),min_point_collision_lower_num=int(T0.sum(1).min()))
        rows.append(row);result[f'point_{band}']=v;result[f'cell_{band}']=vc;print(n,row,flush=True)
    np.savez_compressed(P/f'r09_n{n}.npz',den=S,**result)
    return dict(n=n,rows=rows,elapsed=time.monotonic()-start),result

def main():
    old=np.load(P/'r08_deterministic.npz');assert int(old['den'])==S
    points=[np.c_[old['lo'][i],old['loss_lo'][i]] for i in range(3)];cells=[np.c_[old['cell_lo'][i],old['cell_loss_lo'][i]] for i in range(3)];runs=[]
    for n,m,sub,steps in [(2,8,4,32),(3,12,4,32)]:
        r,rr=run(n,m,sub,steps);runs.append(r)
        for i in range(3):points[i]=np.maximum(points[i],rr[f'point_{i}']);cells[i]=np.maximum(cells[i],rr[f'cell_{i}'])
    low=[];hi=[];changes=[]
    for i in range(3):
        pp=points[i];cc=cells[i];assert np.all(pp.sum(1)<=S) and np.all(cc.sum(1)<=S);g=S-pp.sum(1);cg=S-cc.sum(1);low.append(pp[:,:M]);hi.append(pp[:,:M]+g[:,None]);changes.append(dict(band_nm=[450,550,650][i],point_gap=int(g.max()),cell_gap=int(cg.max()),min_detect=int(pp[:,:M].sum(1).min()),old_point_gap=int((S-old['lo'][i].sum(1)-old['loss_lo'][i]).max()),old_cell_gap=int((S-old['cell_lo'][i].sum(1)-old['cell_loss_lo'][i]).max())))
    np.savez_compressed(P/'r09_intersection.npz',den=S,points=points,cells=cells)
    cert=np.load(P/'r07_certificates.npz');scale=[112,98,70];den=S*500; Wden=8*10**8
    L=np.concatenate([np.asarray(low[k],object).T*scale[k] for k in range(3)]);H=np.concatenate([np.asarray(hi[k],object).T*scale[k] for k in range(3)]);res=[]
    for tag in ['ppp','ppm','pmp','pmm','mpp','mpm','mmp','mmm']:
        W=cert[tag+'_full_W'].astype(object);U=cert[tag+'_full_U'].astype(object);k=U.shape[1];Wp=np.maximum(W,0);Wm=np.minimum(W,0);Up=np.maximum(U,0);Um=np.minimum(U,0)
        ML=Wp@L@Up+Wp@H@Um+Wm@H@Up+Wm@L@Um;MH=Wp@H@Up+Wp@L@Um+Wm@L@Up+Wm@H@Um;Id=np.eye(k,dtype=np.int64).astype(object)*(den*Wden);E=np.maximum(abs(ML-Id),abs(MH-Id));v=F(int(E.sum(1).max()),den*Wden);res.append(dict(block=tag,bound=str(v),display=float(v),passed=v<1))
    out=dict(environment=dict(python=sys.version,numpy=np.__version__,platform=platform.platform()),den=S,runs=runs,intersection=changes,residual=res);(P/'results_r09_transport.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
