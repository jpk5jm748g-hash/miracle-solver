"""Exact no-jump branch in larger RWA ladders, with Duhamel boundary comparison.
This branch is a positive contribution to the full GKSL state. Not a full noisy density.
"""
import verify_r24_device as v
from verify_r24_device import w,old,np,la,ROOT,N,J,g,h,T,CAL
from functools import lru_cache
import json,time

def act(psi,U,ss,d):
    pp=list(ss)+[i for i in range(N) if i not in ss];iv=np.argsort(pp);q=d**len(ss)
    return (U@psi.reshape((d,)*N).transpose(pp).reshape(q,-1)).reshape((d,)*N).transpose(iv).ravel()

def red(psi,ss,d):
    pp=list(ss)+[i for i in range(N) if i not in ss];q=d**len(ss);V=psi.reshape((d,)*N).transpose(pp).reshape(q,-1);return V@V.conj().T

def propagator(G,B,dt):
    q=len(G);A=np.zeros((2*q,2*q),complex);A[:q,:q]=-G.conj().T;A[:q,q:]=B;A[q:,q:]=G
    E=la.expm(dt*A);U=E[q:,q:];V=U.conj().T@E[:q,q:];return U,(V+V.conj().T)/2

@lru_cache(None)
def local(d,gate,phi,ss,case):
    a,n,K=w.ops(d);I=np.eye(d);tau=w.DUR[gate];fac=1.01 if case=='stress' else 1.;dets=[2*np.pi*.02*(-1)**i if case=='stress' else 0. for i in ss];t1,tp=(50.,75.) if case=='stress' else (100.,150.);D=a.T@a/t1+2*(n-I/2)@(n-I/2)/tp
    q=d**len(ss);P=np.zeros((d,d));P[-1,-1]=1;rd=CAL['adjacent_charge_ratios'][d-1]
    if gate=='X':
        hs=list(w.x_h(d,phi,w.fit(phi)[0],case,ss[0]));dt=tau/w.NS;p=w.fit(phi)[0];bs=[((fac*phi/(2*tau)*p[0]*w.env[i])**2+(fac*phi/(2*tau)*p[1]*w.der[i])**2)*rd**2*P for i in range(w.NS)]
    else:
        ni,nj=np.kron(n,I),np.kron(I,n);e=fac*np.pi/(2*tau);hs=[np.kron(K,I)+np.kron(I,K)+dets[0]*ni+dets[1]*nj+e*(np.kron(a.T,a)+np.kron(a,a.T)-ni-nj)+fac*w.CHI*ni@nj];bs=[e*e*rd*rd*(np.kron(P,a.T@a)+np.kron(a.T@a,P))];dt=tau;D=np.kron(D,I)+np.kron(I,D)
    U=np.eye(q,dtype=complex);B=np.zeros((q,q),complex)
    for H,Z in zip(hs,bs):
        step,R=propagator(-1j*H-D/2,Z,dt);B+=U.conj().T@R@U;U=step@U
    return U,(B+B.conj().T)/2,tau

def run(d,m,case,xwidth=.010,zzwidth=.006,periods=20):
    cfg=v.configure(m,True,xwidth=xwidth,zzwidth=zzwidth);local.cache_clear();tic=time.time();a,n,K=w.ops(d);k=np.diag(K);r=np.diag(a.T@a);t1,tp=(50.,75.) if case=='stress' else (100.,150.);fac=1.01 if case=='stress' else 1.;states=np.array(np.unravel_index(np.arange(d**N),(d,)*N)).T;det=2*np.pi*.02*(-1.)**np.arange(N) if case=='stress' else np.zeros(N);loss=np.sum(r[states]/t1+2*(states-.5)**2/tp,axis=1);diag=np.sum(k[states]+states*det,axis=1);zz=np.sum(2*states*np.roll(states,-1,axis=1)-states-np.roll(states,-1,axis=1),axis=1)
    seq=w.v.fusion(1,.2,False);psi=np.zeros(d**N,complex);psi[0]=1;ids=old.embed_indices(N,d);H=old.spin_h(N);E,U=la.eigh(H);t=0.;err=0.;traj=[];by={'X':0.,'SWAP':0.}
    for p in range(periods):
        j=0
        while j<len(seq):
            gate,ss,phi=seq[j]
            if gate=='ZZ':
                assert seq[j+1][0]=='ZZ';psi*=np.exp((-1j*(diag+fac*phi/zzwidth*zz)-loss/2)*zzwidth);t+=zzwidth;j+=2;continue
            if gate=='Z':psi*=np.exp(1j*phi*states.sum(axis=1));j+=1;continue
            for s in ss:
                L,B,tau=local(d,gate,phi,s,case);integ=float(np.trace(B@red(psi,s,d)).real);assert integ>-1e-9;bound=np.sqrt(tau*max(0.,integ));err+=bound;by[gate]+=bound;psi=act(psi,L,s,d)
            t+=tau;j+=1
        ideal=U@(np.exp(-1j*E*T*(p+1))*U[0,:].conj());P0=float(np.vdot(psi,psi).real);amp=float(abs(np.vdot(ideal,psi[ids])));leak=float(P0-np.vdot(psi[ids],psi[ids]).real)
        traj.append(dict(period=p+1,time_us=t,prob_nojump=P0,nojump_overlap=amp**2,extension_vector_bound=err,all_ladder_overlap_lower=max(0.,amp-err)**2,nojump_leakage=leak,loose_full_leakage_upper=min(1.,1-P0+leak+4*err)))
    out=dict(cfg,levels=d,case=case,periods=periods,final=traj[-1],by_gate=by,trajectory=traj,runtime_s=time.time()-tic);print('NOJUMP',{k:x for k,x in out.items() if k!='trajectory'},flush=True);return out
if __name__=='__main__':
    out=[];path=ROOT/'results/r24_nojump.json'
    for m in [2,3,4,6]:
        for case in ['nominal','stress']:
            out.append(run(5,m,case));path.write_text(json.dumps(out,indent=2))
    for case in ['nominal','stress']:
        out.append(run(6,2,case));path.write_text(json.dumps(out,indent=2))
