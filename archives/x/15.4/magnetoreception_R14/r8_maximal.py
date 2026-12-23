"""Exact-law maximal coupling of local jump outcomes; binary64 benchmark.
Common random clocks retained. Additional uniforms independent of clock history.
"""
import r6_trajectories as r6
import numpy as np
from scipy.sparse.linalg import expm_multiply
from concurrent.futures import ProcessPoolExecutor
import argparse,time

def choose(w,u):
    return min(int(np.searchsorted(np.cumsum(w),u,side='right')),len(w)-1)

def pair_step(p,q,u,v):
    m=np.minimum(p,q);c=m.sum();r=min(1.,max(0.,c))
    if u<r or r==1:
        i=choose(m,min(u,np.nextafter(c,0.)));return i,i
    p0=np.maximum(p-m,0);q0=np.maximum(q-m,0)
    return choose(p0,(u-r)/(1-r)*p0.sum()),choose(q0,v*q0.sum())

def old_mismatch(p,q):
    a=np.r_[0,np.cumsum(p)];b=np.r_[0,np.cumsum(q)]
    return 1.-np.maximum(0.,np.minimum(a[1:],b[1:])-np.maximum(a[:-1],b[:-1])).sum()

def worker(seed):
    rng=np.random.default_rng(seed);Ms=r6.MODELS;M=Ms[0];z=rng.normal(size=M['Z'])+1j*rng.normal(size=M['Z']);z/=np.linalg.norm(z);t,events=r6.clock(rng,M['R']);extra=rng.random(len(events));psi=[]
    for M in Ms:
        x=np.zeros(M['d'],complex);x[M['plus']]=z/np.sqrt(2);x[M['minus']]=-z/np.sqrt(2);psi.append(x)
    s=0;old=0.;cum=np.cumsum(Ms[0]['rates']);mismatch=0;sum_tv=0.;sum_old=0.;ng=0;err=0.
    for ei,(end,j,u) in enumerate(events+[(t,-1.,0.)]):
        dt=end-old;old=end
        if dt>0:
            for l,M in enumerate(Ms):
                A=M['A'][s]*dt;psi[l]=expm_multiply(A,psi[l],traceA=A.diagonal().sum())
        if j<0:break
        if j>=Ms[0]['R']:
            if j-Ms[0]['R']<r6.SWITCH[s]:s=1-s
        else:
            idx=np.searchsorted(cum,j,side='right');n=[float(np.vdot(x,x).real) for x in psi]
            if min(n)==0:raise RuntimeError('zero trajectory norm')
            vs=[[o@x for o in M['groups'][idx]] for M,x in zip(Ms,psi)]
            w=[np.array([np.vdot(v,v).real for v in vv]) for vv in vs];err=max(err,*[abs(ww.sum()-nn) for ww,nn in zip(w,n)])
            p,q=[ww/ww.sum() for ww in w];tv=.5*np.abs(p-q).sum();other=old_mismatch(p,q);assert tv<=other+1e-14
            i,k=pair_step(p,q,u,extra[ei]);mismatch+=i!=k;sum_tv+=tv;sum_old+=other;ng+=1
            psi=[vv[ii]*np.sqrt(nn/ww[ii]) for vv,ii,nn,ww in zip(vs,[i,k],n,w)]
    vals=[]
    for M,x in zip(Ms,psi):
        n=float(np.vdot(x,x).real);ps=float(np.linalg.norm(M['P']@x)**2);vals.extend([r6.KS[s]/r6.KMIN*ps,r6.KT[s]/r6.KMIN*(n-ps),n,err])
    return [seed,t,len(events),*vals,s,ng,mismatch,sum_tv,sum_old]

def main():
    p=argparse.ArgumentParser();p.add_argument('--samples',type=int,default=64);p.add_argument('--start',type=int,default=7261000);p.add_argument('--workers',type=int,default=4);p.add_argument('--out',default='r8_maximal.csv');a=p.parse_args();t=time.time()
    header='seed,T_us,candidates,parallel_S,parallel_T,parallel_survival,group_error,transverse_S,transverse_T,transverse_survival,group_error,terminal_state,jump_events,mismatch,sum_tv,sum_inverse_cdf_mismatch'
    with open(a.out,'w') as f,ProcessPoolExecutor(a.workers,initializer=r6.init,initargs=(True,)) as ex:
        f.write(header+'\n');f.flush()
        for i,row in enumerate(ex.map(worker,range(a.start,a.start+a.samples)),1):
            f.write(','.join(format(x,'.17g') for x in row)+'\n');f.flush()
            if i%16==0:print(i,round(time.time()-t,2),flush=True)
    print('completed',a.samples, time.time()-t)
if __name__=='__main__':main()
