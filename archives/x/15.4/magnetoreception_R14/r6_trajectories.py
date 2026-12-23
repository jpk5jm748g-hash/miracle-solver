"""Local Lindblad quantum trajectories with exponential-time sampling.
All eight spins, unequal chemical rates and two-way conformational switching.
Proxy inputs inherited from R5, no native measurements. Exact stochastic identity,
finite sample Hoeffding and numerical exponential-action checks (not interval arithmetic).
Run: python r6_trajectories.py --samples 256 --workers 4
"""
import os
for v in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[v]='1'
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.constants import mu_0,hbar
import r3_spin as r3
import json, argparse, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent
KS=(1.2,.9);KT=(.7,1.1);KMIN=.7; SWITCH=(.8,.3)
Q={'N5':(.8,(0,0,1)),'N10':(-.5,(1,0,1)),'N1':(1.2,(1,1,1))}
GAM={'H':2*np.pi*.04257747892,'N':2*np.pi*.0030766}

def build(A,B,theta,local=True):
    # Electron indices 0 and len(A)+1; remaining factors are nuclear.
    spins=[.5]+[x[1] for x in A]+[.5]+[x[1] for x in B]
    dims=[int(2*s+1) for s in spins]; d=int(np.prod(dims)); e1=0;e2=len(A)+1; Z=d//4
    def embed(O,i):
        return sp.kron(sp.kron(sp.eye(int(np.prod(dims[:i])),format='csr'),sp.csr_matrix(O),format='csr'),sp.eye(int(np.prod(dims[i+1:])),format='csr'),format='csr')
    ops=[[embed(x,i) for x in r3.spin(s)] for i,s in enumerate(spins)]
    sdot=sum(ops[e1][i]@ops[e2][i] for i in range(3));eye=sp.eye(d,format='csr',dtype=complex);P=(eye/4-sdot).tocsr();T=eye-P
    b=.05*r3.direction(theta);hz=sum(r3.G*b[j]*(ops[e1][j]+ops[e2][j]) for j in range(3));hf=sp.csr_matrix((d,d),dtype=complex);hq=hf.copy()
    for rows,e in [(A,e1),(B,e2)]:
        for i,row in enumerate(rows,e+1):
            name,s,xx,yy,zz,xy,xz,yz=row;tensor=np.array([[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]])
            for u in range(3):
                hz-=GAM[name[0]]*b[u]*ops[i][u]
                for v in range(3):
                    if tensor[u,v]:hf+=r3.G*tensor[u,v]*(ops[e][u]@ops[i][v])
            if name in Q:
                q,ax=Q[name];ax=np.asarray(ax,float);ax/=np.linalg.norm(ax);O=sum(ax[j]*ops[i][j] for j in range(3));hq+=q*(O@O-2*eye/3)
    Aeff=[]; Hs=[]
    for s,(scale,r,J) in enumerate([(1,1.8,0),(1.01,2,5)]):
        dd=mu_0/(4*np.pi)*(r3.g*r3.muB)**2/hbar/(r*1e-9)**3*1e-6
        H=(hz+scale*hf+hq+(J+dd)*sdot-3*dd*(ops[e1][2]@ops[e2][2])).tocsr();H.eliminate_zeros();Hs.append(H)
        Aeff.append((-1j*H-.5*((KS[s]-KMIN)*P+(KT[s]-KMIN)*T)).tocsr())
    # Group channel sum L†L = rate I, hence state-independent jump clocks.
    groups=[]; rates=[]
    if local:
        for e,rate in [(e1,.4),(e2,.6)]:groups.append([2*ops[e][2]]);rates.append(rate/4)
        for i,s in enumerate(spins):
            if i not in [e1,e2]:groups.append([o/np.sqrt(s*(s+1)) for o in ops[i]]);rates.append(.15*s*(s+1))
    rates=np.array(rates);R=rates.sum()
    na=int(np.prod(dims[1:e2])); nb=int(np.prod(dims[e2+1:]));db=2*nb
    ia=np.arange(na)[:,None];ib=np.arange(nb)[None,:];plus=(ia*db+nb+ib).ravel();minus=((na+ia)*db+ib).ravel()
    return dict(d=d,Z=Z,A=Aeff,H=Hs,P=P,plus=plus,minus=minus,groups=groups,rates=rates,R=R,nnz=[h.nnz for h in Hs])

def clock(rng,R):
    # Uniformized conformational switching with max rate and independent local jump clock.
    t=rng.exponential(1/KMIN);events=[];x=0.;rate=R+max(SWITCH)
    while True:
        x+=rng.exponential(1/rate)
        if x>=t:break
        events.append((x,rng.random()*rate,rng.random()))
    return t,events

def evolve(M,z,t,events,split=1):
    psi=np.zeros(M['d'],complex);psi[M['plus']]=z/np.sqrt(2);psi[M['minus']]=-z/np.sqrt(2)
    s=0;old=0.;cum=np.cumsum(M['rates']);check=0.
    for end,j,u in events+[(t,-1.,0.)]:
        dt=end-old; old=end
        if dt>0:
            for _ in range(split):psi=expm_multiply(M['A'][s]*(dt/split),psi,traceA=M['A'][s].diagonal().sum()*(dt/split))
        if j<0:break
        if j>=M['R']:
            if j-M['R']<SWITCH[s]:s=1-s
        else:
            idx=np.searchsorted(cum,j,side='right');g=M['groups'][idx];n0=float(np.vdot(psi,psi).real);v=[o@psi for o in g];p=np.array([np.vdot(x,x).real for x in v]);check=max(check,abs(p.sum()-n0))
            if p.sum()==0:break
            i=min(np.searchsorted(np.cumsum(p),u*p.sum(),side='right'),len(p)-1)
            psi=v[i]*np.sqrt(n0/p[i])
    n=float(np.vdot(psi,psi).real);ps=float(np.linalg.norm(M['P']@psi)**2);p=KS[s]/KMIN*ps;pt=KT[s]/KMIN*(n-ps)
    assert -.00000001<=p<=max(KS)/KMIN+1e-8 and n<=1+1e-8
    return p,pt,n,check

MODELS=None

def init(full):
    global MODELS
    A,B=(r3.A,r3.B) if full else ([r3.A[0]],[r3.B[0]])
    MODELS=[build(A,B,t) for t in (0,90)]

def worker(args):
    seed,split=args;rng=np.random.default_rng(seed);m=MODELS[0];z=rng.normal(size=m['Z'])+1j*rng.normal(size=m['Z']);z/=np.linalg.norm(z);t,events=clock(rng,m['R'])
    vals=[evolve(M,z,t,events,split) for M in MODELS];return [seed,t,len(events),*vals[0],*vals[1]]

def summarize(a):
    n=len(a);x=a[:,3];y=a[:,7];d=y-x;B=max(KS)/KMIN;alpha=.05
    rad=B*np.sqrt(2*np.log(2/alpha)/n)
    return dict(N=n,parallel=float(x.mean()),transverse=float(y.mean()),contrast=float(d.mean()),contrast_sd=float(d.std(ddof=1)),contrast_SE=float(d.std(ddof=1)/np.sqrt(n)),hoeffding_95=[float(max(-1,d.mean()-rad)),float(min(1,d.mean()+rad))],hoeffding_radius=float(rad),product_ledger_sample_means=[float((a[:,3]+a[:,4]).mean()),float((a[:,7]+a[:,8]).mean())],max_group_norm_error=float(max(a[:,6].max(),a[:,10].max())),mean_events=float(a[:,2].mean()))

def main():
    p=argparse.ArgumentParser();p.add_argument('--samples',type=int,default=128);p.add_argument('--workers',type=int,default=4);p.add_argument('--reduced',action='store_true');p.add_argument('--start',type=int,default=6132800);args=p.parse_args();t=time.time();tag='reduced' if args.reduced else 'full'
    init(not args.reduced);print('model',MODELS[0]['d'],MODELS[0]['R'],MODELS[0]['nnz'],flush=True)
    seeds=list(range(args.start,args.start+args.samples))
    with ProcessPoolExecutor(args.workers,initializer=init,initargs=(not args.reduced,)) as ex:
        rows=[]
        for row in ex.map(worker,[(s,1) for s in seeds],chunksize=1):
            rows.append(row)
            if len(rows)%16==0: print(tag,len(rows),round(time.time()-t,1),flush=True)
    a=np.asarray(rows);np.savetxt(ROOT/f'r6_{tag}_trajectories.csv',a,delimiter=',',header='seed,T_us,candidates,parallel_S,parallel_T,parallel_survival,parallel_group_error,transverse_S,transverse_T,transverse_survival,transverse_group_error',comments='')
    info=summarize(a);info.update(d=MODELS[0]['d'],Z=MODELS[0]['Z'],rate=float(MODELS[0]['R']),nnz=MODELS[0]['nnz'],runtime_s=time.time()-t)
    # Same path, split each exponential in two; numerical check only.
    diffs=[]
    for seed in seeds[:min(4,len(seeds))]:
        v=np.asarray(worker((seed,2)));w=a[seed-seeds[0]];diffs.append(float(np.max(abs(v[3:]-w[3:]))))
    info['max_split_exponential_difference']=max(diffs);(ROOT/f'r6_{tag}_trajectories.json').write_text(json.dumps(info,indent=2)+'\n');print(info,flush=True)
if __name__=='__main__':main()
