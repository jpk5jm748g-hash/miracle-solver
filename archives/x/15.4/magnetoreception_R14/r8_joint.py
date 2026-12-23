"""Direct-sum shared-instrument radical-pair trajectory estimator.
Model: inherited R6 eight-spin proxy, binary64 propagation, not interval certified.
"""
import r6_trajectories as r6
import numpy as np
from scipy.sparse.linalg import expm_multiply
from concurrent.futures import ProcessPoolExecutor
import time, argparse

def evolve_pair(Ms,z,t,events):
    psi=[]
    for M in Ms:
        x=np.zeros(M['d'],complex);x[M['plus']]=z/np.sqrt(2);x[M['minus']]=-z/np.sqrt(2);psi.append(x)
    s=0;old=0.;cum=np.cumsum(Ms[0]['rates']);check=0.;maxsum=2.
    for end,j,u in events+[(t,-1.,0.)]:
        dt=end-old;old=end
        if dt>0:
            for l,M in enumerate(Ms):
                A=M['A'][s]*dt;psi[l]=expm_multiply(A,psi[l],traceA=A.diagonal().sum())
        if j<0:break
        if j>=Ms[0]['R']:
            if j-Ms[0]['R']<r6.SWITCH[s]:s=1-s
        else:
            idx=np.searchsorted(cum,j,side='right');n0=sum(np.vdot(x,x).real for x in psi)
            v=[[o@x for o in M['groups'][idx]] for M,x in zip(Ms,psi)]
            p=np.array([sum(np.vdot(vv[a],vv[a]).real for vv in v) for a in range(len(v[0]))]);check=max(check,abs(p.sum()-n0))
            if p.sum()==0:break
            i=min(np.searchsorted(np.cumsum(p),u*p.sum(),side='right'),len(p)-1)
            psi=[vv[i]*np.sqrt(n0/p[i]) for vv in v]
            maxsum=max(maxsum,sum(np.vdot(x,x).real for x in psi))
    vals=[]
    for M,x in zip(Ms,psi):
        n=float(np.vdot(x,x).real);ps=float(np.linalg.norm(M['P']@x)**2)
        vals.extend([r6.KS[s]/r6.KMIN*ps,r6.KT[s]/r6.KMIN*(n-ps),n,check])
    assert maxsum<=2+1e-8
    return [*vals,s,maxsum]

def worker(seed):
    rng=np.random.default_rng(seed);M=r6.MODELS[0];z=rng.normal(size=M['Z'])+1j*rng.normal(size=M['Z']);z/=np.linalg.norm(z);t,events=r6.clock(rng,M['R']);return [seed,t,len(events),*evolve_pair(r6.MODELS,z,t,events)]

def main():
    p=argparse.ArgumentParser();p.add_argument('--samples',type=int,default=128);p.add_argument('--start',type=int,default=7261000);p.add_argument('--workers',type=int,default=4);p.add_argument('--reduced',action='store_true');a=p.parse_args();t=time.time()
    name='r8_joint_reduced.csv' if a.reduced else 'r8_joint_full.csv'
    header='seed,T_us,candidates,parallel_S,parallel_T,parallel_survival,group_error,transverse_S,transverse_T,transverse_survival,group_error,terminal_state,max_pair_norm'
    with open(name,'w') as f,ProcessPoolExecutor(a.workers,initializer=r6.init,initargs=(not a.reduced,)) as ex:
        f.write(header+'\n');f.flush()
        for i,row in enumerate(ex.map(worker,range(a.start,a.start+a.samples)),1):
            f.write(','.join(format(x,'.17g') for x in row)+'\n');f.flush()
            if i%16==0: print(i,round(time.time()-t,2),flush=True)
    print('completed',a.samples,'seconds',time.time()-t,flush=True)
if __name__=='__main__':main()
