"""R13 finite positive boundary-weight QMC. No full Fock matrices in sampler.
Ideal-real analysis: see R13. Finite precision, overflow and small amplitudes
are not rigorously certified by this demonstration implementation.
Run directly for a fixed-seed independent small-system comparison.
"""
import numpy as np, math, json
from scipy.linalg import expm
from pathlib import Path

def sample(Ku,Kd,U,p,q,beta,M,s,h,seed=1,j=None):
    if M<1 or s<1 or h<1: raise ValueError('positive integer M,s,h required')
    if j is None: j=M%2
    if j not in (0,1,2) or M<j or (M-j)%2 or M==0: raise ValueError('invalid retained count')
    n=len(U); tau=beta/M; r=(M-j)//2; U=np.asarray(U); rng=np.random.default_rng(seed)
    c=np.sum(abs(U))/4; amp=np.sqrt(tau*abs(U)); spin=np.where(U>=0,-1.,1.); shift=np.where(U>=0,0.,-1.)
    E=[expm(-tau*Ku/2),expm(-tau*Kd/2)]; d=math.comb(n,p)*math.comb(n,q)
    def frame(k): return np.linalg.qr(rng.normal(size=(n,k))+1j*rng.normal(size=(n,k)))[0]
    def layer(z,half=False):
        g=amp*z; scalar=np.exp((-tau*c+g@shift)*(0.5 if half else 1.))
        T=[E[0]*np.exp(g*(.5 if half else 1)),E[1]*np.exp(g*spin*(.5 if half else 1))]
        if not half: T=[T[i]@E[i] for i in range(2)]
        return T,scalar
    weights=[]; states=[]
    for _ in range(s):
        Q=[frame(p),frame(q)]; R=[frame(p),frame(q)]; y=rng.normal(size=(j,n)); ends=[layer(z,True) for z in y]; acc=0j
        for _ in range(h):
            T=[np.eye(n,dtype=complex),np.eye(n,dtype=complex)]; scalar=1.
            for z in rng.normal(size=(r,n)):
                L,b=layer(z); scalar*=b; T=[L[i]@T[i] for i in range(2)]
            if j==1:
                L,b=ends[0]; scalar*=b; T=[T[i]@L[i] for i in range(2)]
            if j==2:
                L,b=ends[0]; F,f=ends[1]; scalar*=b*f; T=[L[i].conj().T@T[i]@F[i] for i in range(2)]
            acc+=scalar*np.linalg.det(Q[0].conj().T@T[0]@R[0])*np.linalg.det(Q[1].conj().T@T[1]@R[1])
        w=float(d*d*abs(acc/h)**2)
        if not np.isfinite(w): raise FloatingPointError('nonfinite weight; use stabilized arithmetic')
        weights.append(w);states.append((Q,R,y))
    w=np.array(weights); z=float(w.mean()); index=int(rng.choice(s,p=w/w.sum())) if w.sum()>0 else 0
    return z,states[index],w

if __name__=='__main__':
    from verify_r13 import setup
    n,p,q,M,beta=3,1,2,4,.36
    Ks,U,H,su,sd,tau,B,cp,S,C,Rmax=setup(n,p,q,M,beta); Z=np.trace(np.linalg.matrix_power(B,M)).real
    r=M//2; X=np.eye(len(B))
    for _ in range(r): X=cp(X)
    ratio=float(np.trace(X).real/Z); out=[]
    for h in (1,8,32):
        z,state,w=sample(*Ks,U,p,q,beta,M,600,h,seed=12345+h,j=0)
        bias=(ratio-1)/h; target=Z*(1+bias); se=float(w.std(ddof=1)/math.sqrt(len(w)))
        assert abs(z-target)<8*se+1e-8
        out.append(dict(h=h,s=len(w),Z_M=float(Z),estimate=z,exact_mean=float(target),relative_bias=bias,mean_se=se,certified_bias_bound=float((math.exp(r*tau*Rmax)-1)/h),all_weights_nonnegative=bool(np.all(w>=0))))
    # Test retained field sampler branches, including zero interior paths.
    retained=[]
    for M,j in ((1,1),(2,2),(3,1),(4,2)):
        z,st,w=sample(*Ks,U,p,q,beta,M,150,4,seed=42+M,j=j);assert np.all(w>=0) and len(st[2])==j
        retained.append(dict(M=M,j=j,estimate=z,all_weights_nonnegative=True))
    data=dict(no_retained=out,retained=retained)
    (Path(__file__).resolve().parents[1]/'results'/'coherent_boundary_qmc.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
