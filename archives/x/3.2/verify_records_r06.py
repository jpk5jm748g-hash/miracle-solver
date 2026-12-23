"""Exact factorization checks by enumeration; numerical entropy/Fisher checks."""
from collections import defaultdict
from itertools import product
from pathlib import Path
import json
import numpy as np
from scipy.special import expit, xlogy
from verify_r05 import model
from verify_r06 import finiteV, J

def paths(m,N):
    M,B=m['M'],m['B']
    def rec(z,path):
        if len(path)==2*N+1:
            yield path;return
        for j in np.flatnonzero(M[z]):
            for k in range(4):yield from rec(k,path+(int(j),k))
    for i in range(4):yield from rec(i,(i,))

def typ(path):
    C=np.zeros((4,4),int);D=C.copy()
    for i,j,k in zip(path[::2],path[1::2],path[2::2]):C[i,j]+=1;D[j,k]+=1
    return (path[0],path[-1],*C.ravel().tolist(),*D.ravel().tolist())
def prob(m,path,reverse=False):
    M,B=m['M'],m['B'];p=m['pi'][path[-1] if reverse else path[0]]
    for i,j,k in zip(path[::2],path[1::2],path[2::2]):p*=M[j,i]*B[k,j] if reverse else M[i,j]*B[j,k]
    return p

def hmm(m,e,seq):
    q=np.array([1-2*e,e,e]);p=m['pi'].copy()
    for r in seq:p=p@((m['M']*q[(r-J)%3])@m['B'])
    return p.sum()

def main():
    N=3;bh=.5;bc=2.;x=1.1;y=1.8;e=.01;h=1e-5
    get=lambda t:model(expit(-t),expit(-bc),x,y)
    m,mp,mm=get(bh),get(bh+h),get(bh-h);allp=list(paths(m,N));p=np.array([prob(m,z) for z in allp]);q=np.array([prob(m,z,True) for z in allp]);dp=np.array([(prob(mp,z)-prob(mm,z))/(2*h) for z in allp]);groups=defaultdict(list)
    for i,path in enumerate(allp):groups[typ(path)].append(i)
    gP=np.array([p[g].sum() for g in groups.values()]);gQ=np.array([q[g].sum() for g in groups.values()]);gD=np.array([dp[g].sum() for g in groups.values()])
    FI=lambda p,d:np.sum(d*d/p);KL=lambda p,q:np.sum(xlogy(p,p/q));H=lambda p:-np.sum(xlogy(p,p))
    ratio_res=max(np.ptp(np.log(p[g]/q[g])) for g in groups.values());fi_res=abs(FI(p,dp)-FI(gP,gD));kl_res=abs(KL(p,q)-KL(gP,gQ));cond=sum(gP[i]*H(p[g]/gP[i]) for i,g in enumerate(groups.values()));entropy_res=abs(H(p)-H(gP)-cond)
    seq=list(product(range(3),repeat=N));pp=np.array([hmm(m,e,z) for z in seq]);pd=np.array([(hmm(mp,e,z)-hmm(mm,e,z))/(2*h) for z in seq]);qq=np.array([1-2*e,e,e]);explicit=np.zeros(len(seq))
    for i,path in enumerate(allp):
        js=[int(J[a,b]) for a,b in zip(path[::2],path[1::2])]
        for t,z in enumerate(seq):explicit[t]+=p[i]*np.prod(qq[(np.array(z)-js)%3])
    mean_der=-N*m['s']*m['r']*m['ph']*(1-m['ph'])/(1-m['lam']);k=1-3*e;A=m['s']*m['pneq'];V=finiteV(m,N)+N*(2*e/k**2+3*e*A/k);fi_lower=mean_der**2/V;fi_hidden=FI(pp,pd);fi_full=FI(p,dp)
    assert max(abs(p.sum()-1),abs(q.sum()-1),abs(pp.sum()-1),ratio_res,fi_res,kl_res,entropy_res,np.max(abs(pp-explicit)))<1e-9
    assert fi_lower<=fi_hidden+1e-9<=fi_full+2e-9
    r=dict(N=N,complete_paths=len(allp),sufficient_types=len(groups),noisy_records=len(seq),full_FI=fi_full,type_FI=FI(gP,gD),noisy_record_FI=fi_hidden,current_sum_FI_lower=fi_lower,KL=KL(p,q),type_KL=KL(gP,gQ),full_entropy=H(p),type_entropy=H(gP),conditional_rank_entropy=cond,max_group_logratio_spread=ratio_res,FI_residual=fi_res,KL_residual=kl_res,entropy_chain_residual=entropy_res,HMM_enumeration_residual=float(np.max(abs(pp-explicit))))
    Path(__file__).with_name('results_records_r06.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r,indent=2))
if __name__=='__main__':main()
