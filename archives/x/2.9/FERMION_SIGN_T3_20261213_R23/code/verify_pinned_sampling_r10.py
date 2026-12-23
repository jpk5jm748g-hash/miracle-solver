"""Exhaustive finite-volume test of the pinned-trace sampler (R10).
Run: OPENBLAS_NUM_THREADS=1 python code/verify_pinned_sampling_r10.py
"""
import itertools as it,json,math
import numpy as np
from scipy.linalg import expm
import verify_euler_cluster_r10 as v
v.U=np.array([1.,.8,1.3,.5]); v.vu=np.array([.2,-.1,.12,-.03]); v.vd=np.array([-.11,.02,.04,.07])
v.edges=[(i,j,.003*tu/abs(tu),.003*td/abs(td)) for i,j,tu,td in v.edges]
blocks=v.build(); n=v.n; beta=v.beta; k=v.k
states={}
for s in range(1<<(2*n)):
    states.setdefault(((s&((1<<n)-1)).bit_count(),(s>>n).bit_count()),[]).append(s)
local_probs=[]
for U,a,b in zip(v.U,v.vu,v.vd):
    energies=np.array([U*(x-.5)*(y-.5)+a*x+b*y for x,y in it.product([0,1],repeat=2)])
    w=np.exp(-beta*(energies-min(energies)));local_probs.append(w/w.sum())
pstar=float(np.min(local_probs)); J=.006; rho=beta*J/(pstar*v.rstar);assert rho<1

def diagonals(M):
    co=np.zeros((1<<(2*n),k+1),complex); exact=np.zeros(1<<(2*n),complex)
    for (d,mats),ss in zip(blocks,states.values()):
        h=len(d);T=sum(mats);zero=np.zeros((h,h),complex)
        if M is None:
            A=np.diag(-beta*d);B=-beta*T
            X=expm(np.kron(np.eye(k+1),A)+np.kron(np.diag(np.ones(k),1),B))
            co[ss]=np.array([np.diag(X[:h,i*h:(i+1)*h]) for i in range(k+1)]).T
            exact[ss]=np.diag(expm(-beta*(np.diag(d)+T)))
        else:
            dt=beta/M;D=np.exp(-dt*d/2);powers=[np.eye(h,dtype=complex)]
            for j in range(1,k+1):powers.append(powers[-1]@(-dt*T)/j)
            step=[D[:,None]*P*D[None,:] for P in powers];total=[np.eye(h,dtype=complex)]+[zero.copy() for _ in range(k)]
            for _ in range(M):total=[sum((total[j]@step[i-j] for j in range(i+1)),zero.copy()) for i in range(k+1)]
            co[ss]=np.array([np.diag(P) for P in total]).T
            exact[ss]=np.diag(np.linalg.matrix_power(D[:,None]*expm(-dt*T)*D[None,:],M))
    assert np.max(abs(co.imag))<1e-12 and np.max(abs(exact.imag))<1e-12
    return co.real,exact.real

def verify(M):
    co,exact=diagonals(M);m=6;tail=n/4*rho**m
    # Local occupation value 2*n_up+n_down.
    config=np.array([[2*(s>>i&1)+(s>>(n+i)&1) for i in range(n)] for s in range(1<<(2*n))]); approx={};truth={};maxerr=0.
    for length in range(n+1):
        for p in it.product(range(4),repeat=length):
            mask=np.all(config[:,:length]==np.array(p,dtype=int)[None,:],axis=1);a=co[mask].sum(0);z=exact[mask].sum();b=v.log_series(a);logest=math.log(a[0])+sum(b[1:m]);err=abs(logest-math.log(z));maxerr=max(maxerr,err);assert err<=tail+1e-12
            approx[p]=math.exp(logest);truth[p]=z
    def prob(p):
        out=1.
        for j,a in enumerate(p):
            pre=p[:j];out*=approx[pre+(a,)]/sum(approx[pre+(b,)] for b in range(4))
        return out
    tv=.5*sum(abs(prob(p)-truth[p]/truth[()]) for p in it.product(range(4),repeat=n));assert tv<=n*math.expm1(2*tail)+1e-12
    return {'prefixes':len(approx),'max_log_error':maxerr,'tail_bound':tail,'sequential_TV':tv}

result={'atomic_min_probability':pstar,'beta_J':beta*J,'rho_pinned':rho,'M3':verify(3),'Gibbs':verify(None)}
text=json.dumps(result,indent=2)+'\n';(v.ROOT/'results'/'verify_pinned_sampling_r10.json').write_text(text);print(text)
