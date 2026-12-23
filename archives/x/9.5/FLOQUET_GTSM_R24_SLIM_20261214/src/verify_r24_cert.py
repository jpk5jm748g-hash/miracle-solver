"""Selected actual routing design: shared-edge diagonal layers with local exact drift/noise.
Trace-norm analytical splitting envelope + state-dependent extension hybrid.
"""
import verify_r24_parallel as pp
from verify_r24_parallel import v,w,old,np,la,ROOT,N,J,g,h,T,CAL
from verify_r23_certificate import transform
import json,time,math
from functools import lru_cache

@lru_cache(None)
def diag_channels(d,phi,tau,case,sub):
    a,n,K=w.ops(d);states=np.array(np.unravel_index(np.arange(d**N),(d,)*N)).T
    fac=1.01 if case=='stress' else 1.;H=fac*phi/tau*np.sum(2*states*np.roll(states,-1,axis=1)-states-np.roll(states,-1,axis=1),axis=1)
    dt=tau/sub;u=np.exp(-1j*H*dt);t1,tp=(50.,75.) if case=='stress' else (100.,150.)
    cs=[]
    for i in range(N):
        det=2*np.pi*.02*(-1)**i if case=='stress' else 0.;cs.append(la.expm(dt/2*old.lind(K+det*n,[a/np.sqrt(t1),n*np.sqrt(2/tp)])))
    # One Lie half-step error <= h^2/8 * commutator norm; two halves <= h^2/4.
    r2=float(la.norm(a,2)**2);comm=2*N*abs(fac*phi/tau)*(4*(d-1)-2)*r2/t1
    return u,cs,tau*tau*comm/(4*sub)

def diag_apply(rho,d,phi,tau,case,sub):
    u,cs,err=diag_channels(d,phi,tau,case,sub)
    for _ in range(sub):
        for i,S in enumerate(cs):rho=old.apply(rho,S,(i,),N,d)
        rho=u[:,None]*rho*u.conj()[None,:]
        for i,S in enumerate(cs):rho=old.apply(rho,S,(i,),N,d)
    return rho,err

def local_compare(p,S,gate,ss,phi,case,tau):
    q=len(p);k=len(ss);D=5 if k==1 else 4;z=D**k;ind=old.embed_indices(k,D) if False else np.array([sum(int(b)*D**(k-i-1) for i,b in enumerate(np.base_repr(j,base=3).zfill(k))) for j in range(q)]);inds=(ind[:,None]*q+np.arange(q)[None,:]).ravel()
    ev,U=la.eigh((p+p.conj().T)/2);assert ev.min()>-1e-9
    R=(U*np.sqrt(np.maximum(ev,0)))@U.conj().T;vec=R.ravel();pure=np.outer(vec,vec.conj());big=np.zeros((z*q,z*q),complex);big[np.ix_(inds,inds)]=pure
    S4,I4,_=w.ch(D,gate,phi,case,ss);rb=transform(S4,big,z,q);rb[np.ix_(inds,inds)]-=transform(S,pure,q,q)
    term=float(sum(abs(la.eigvalsh((rb+rb.conj().T)/2))));pe=np.zeros((z,z),complex);pe[np.ix_(ind,ind)]=p;integ=(I4@pe.ravel()).real;assert integ>-1e-9
    tail=2*np.sqrt(tau*max(0.,integ));direct=term
    if D==5:
        Sdirect,_,_=w.ch(4,gate,phi,case,ss);ii=np.arange(3*q);rr=np.zeros((4*q,4*q),complex);rr[np.ix_(ii,ii)]=pure;rr=transform(Sdirect,rr,4,q);rr[np.ix_(ii,ii)]-=transform(S,pure,q,q);direct=float(sum(abs(la.eigvalsh((rr+rr.conj().T)/2))))
    return term,tail,direct

def run(case,sub=4,periods=20,m=2,xwidth=.010,zzwidth=.006):
    cfg=v.configure(m,True,xwidth=xwidth,zzwidth=zzwidth);d=3;tic=time.time();rho=np.zeros((d**N,d**N),complex);rho[0,0]=1;idx=old.embed_indices(N,d);ideal=old.ideal_states(N,.2,periods)[0];seq=w.v.fusion(1,.2,False);layers=[];i=0
    while i<len(seq):
        gate,ss,phi=seq[i]
        if gate=='ZZ':assert seq[i+1][0]=='ZZ';layers.append(('ALL_ZZ',None,phi));i+=2
        else:layers.append((gate,ss,phi));i+=1
    err=0.;dist=0.;tail=0.;dir4=0.;maxleak=0.;t=0.;traj=[];by={'X':0.,'SWAP':0.}
    for p in range(periods):
        for gate,ss,phi in layers:
            if gate=='ALL_ZZ':rho,e=diag_apply(rho,d,phi,zzwidth,case,sub);t+=zzwidth;err+=e
            else:
                for s in ss:
                    S,_,tau=w.v.gate_channel(d,gate,phi,case,s)
                    if gate in ('X','SWAP'):
                        u,b,c=local_compare(old.red(rho,s,N,d),S,gate,s,phi,case,tau);dist+=u;tail+=b;dir4+=c;by[gate]+=u+b
                    rho=old.apply(rho,S,s,N,d)
                t+=tau
            bd=min(2.,err+max(dir4,dist+tail));maxleak=max(maxleak,1-np.trace(rho[np.ix_(idx,idx)]).real+bd/2)
        pr=rho[np.ix_(idx,idx)];over=float(np.trace(pr@ideal[p]).real);energy=abs(old.energy(rho,N,d)+J+h)
        traj.append(dict(period=p+1,time_us=t,overlap=over,trace_bound=bd,overlap_lower=max(0.,over-bd/2),leakage=float(1-np.trace(pr).real),max_prefix_leakage_bound=min(1.,maxleak),energy_error=energy,energy_upper=energy+(abs(J)+abs(g)+abs(h))*bd))
    out=dict(cfg,case=case,sub=sub,periods=periods,local_hybrid=dist,extension_tail=tail,direct4=dir4,split_bound=err,trace_bound=bd,by_gate=by,trace_error=float(abs(np.trace(rho)-1)),runtime_s=time.time()-tic,trajectory=traj,final=traj[-1]);out['pass_evaluated_bounds']=bool(traj[-1]['overlap_lower']>=.9 and maxleak<=.01 and traj[-1]['energy_upper']<=.1)
    print('CERT24',{k:x for k,x in out.items() if k!='trajectory'},flush=True);return out
if __name__=='__main__':
    out=[];path=ROOT/'results/r24_certificate.json'
    for case in ['nominal','stress']:
        out.append(run(case));path.write_text(json.dumps(out,indent=2))
