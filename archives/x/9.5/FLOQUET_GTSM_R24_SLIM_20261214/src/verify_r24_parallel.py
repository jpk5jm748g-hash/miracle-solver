"""Full six-qutrit parallel ZZ propagation; no independent overlapping-pair assumption.
Converged Strang splitting in ZZ layer, independently test small exact Liouvillian.
"""
import verify_r24_device as v
from verify_r24_device import w,old,np,la,ROOT,N,J,g,h,T,CAL
import json,time,math
from functools import lru_cache
from scipy.sparse import diags,coo_matrix
from scipy.sparse.linalg import expm_multiply

@lru_cache(None)
def diag_data(d,nsite,phi,tau,case):
    a,n,K=w.ops(d);levels=np.diag(n);k=np.diag(K);state=np.array(np.unravel_index(np.arange(d**nsite),(d,)*nsite)).T
    det=2*np.pi*.02*(-1.)**np.arange(nsite) if case=='stress' else np.zeros(nsite)
    e=np.sum(k[state]+state*det,axis=1);fac=1.01 if case=='stress' else 1.
    e+=fac*phi/tau*np.sum(2*state*np.roll(state,-1,axis=1)-state-np.roll(state,-1,axis=1),axis=1)
    t1,tp=(50.,75.) if case=='stress' else (100.,150.) if case=='nominal' else (np.inf,np.inf)
    F=[np.sqrt(1/t1)*a,np.sqrt(2/tp)*n];L=old.lind(np.zeros((d,d)),[f for f in F if np.any(f)])
    return e,L,F

def diag_split(rho,d,nsite,phi,tau,case,sub):
    e,L,_=diag_data(d,nsite,phi,tau,case);dt=tau/sub;u=np.exp(-1j*e*dt);S=la.expm(dt/2*L)
    for _ in range(sub):
        for i in range(nsite):rho=old.apply(rho,S,(i,),nsite,d)
        rho=u[:,None]*rho*u.conj()[None,:]
        for i in range(nsite):rho=old.apply(rho,S,(i,),nsite,d)
    return rho

def check_exact():
    # Three sites (triangle), all three overlapping edges. Full Liouvillian, no shared-site factorization.
    d=3;n=3;phi=-.24;tau=.01;case='stress';e,L,F=diag_data(d,n,phi,tau,case);dim=d**n
    ff=[]
    for i in range(n):
        for f in F:
            x=np.array([[1.]])
            for j in range(n):x=np.kron(x,f if i==j else np.eye(d))
            ff.append(x)
    rng=np.random.default_rng(2414);p=rng.normal(size=dim)+1j*rng.normal(size=dim);p/=la.norm(p);rho=np.outer(p,p.conj());H=np.diag(e);target=la.expm(tau*old.lind(H,ff))@rho.ravel();target=target.reshape(dim,dim)
    out=[]
    for sub in [1,2,4,8,16,32]:
        r=diag_split(rho,d,n,phi,tau,case,sub);err=float(np.sum(abs(la.eigvalsh(r-target))));out.append([sub,err])
    assert out[-1][1]<out[0][1]
    print('DIAG EXACT',out,flush=True);return out

def run(case,m=2,sub=1,periods=20,d=3,xwidth=.015,zzwidth=.010,delta=.2):
    cfg=v.configure(m,True,xwidth=xwidth,zzwidth=zzwidth);tic=time.time();rho=np.zeros((d**N,d**N),complex);rho[0,0]=1;idx=old.embed_indices(N,d);ideal=old.ideal_states(N,delta,periods)[0];seq=w.v.fusion(1,delta,False);layers=[];i=0
    while i<len(seq):
        gate,ss,phi=seq[i]
        if gate=='ZZ':
            assert seq[i+1][0]=='ZZ' and seq[i+1][2]==phi;layers.append(('ALL_ZZ',None,phi));i+=2
        else:layers.append((gate,ss,phi));i+=1
    t=0;maxleak=0;out=[];trace_err=0
    for p in range(periods):
        for gate,ss,phi in layers:
            if gate=='ALL_ZZ':rho=diag_split(rho,d,N,phi,zzwidth,case,sub);t+=zzwidth
            else:
                for s in ss:
                    S,_,tau=w.v.gate_channel(d,gate,phi,case,s);rho=old.apply(rho,S,s,N,d)
                t+=tau
            maxleak=max(maxleak,1-np.trace(rho[np.ix_(idx,idx)]).real);trace_err=max(trace_err,abs(np.trace(rho)-1))
        pr=rho[np.ix_(idx,idx)];over=float(np.trace(pr@ideal[p]).real);out.append({'period':p+1,'time_us':t,'overlap':over,'leakage':float(1-np.trace(pr).real),'energy_error':abs(old.energy(rho,N,d)+J+h)})
    r=dict(cfg,case=case,sub=sub,levels=d,periods=periods,delta=delta,physical_us=t,overlap=over,max_layer_leakage=float(maxleak),energy_error=out[-1]['energy_error'],trace_error=float(trace_err),runtime_s=time.time()-tic,trajectory=out);r['pass_model']=bool(over>=.9 and maxleak<=.01 and r['energy_error']<=.1);assert trace_err<1e-8
    print('PARALLEL', {k:x for k,x in r.items() if k!='trajectory'},flush=True);return r

def main():
    p=ROOT/'results/r24_parallel.json';out={'scope':'RWA disjoint X/SWAP, shared-site full diagonal ZZ, Strang convergence not interval-certified','small_exact':check_exact(),'runs':[]};p.write_text(json.dumps(out,indent=2))
    for m,x,z,sub in [(2,.015,.010,1),(2,.012,.008,1),(3,.012,.008,1),(2,.010,.006,1),(2,.012,.008,2),(2,.012,.008,4)]:
        for case in ['nominal','stress'] if sub==1 else ['stress']:
            out['runs'].append(run(case,m,sub,xwidth=x,zzwidth=z));p.write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
