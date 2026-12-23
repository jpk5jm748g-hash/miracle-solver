"""R21 supplementary independent checks. All spectral grouping here is diagnostic.
The gate-level blueprint is generated before gate tests. No physical bath is simulated by the gates.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh, expm
from scipy.sparse import csr_matrix, kron, eye
from scipy.sparse.linalg import expm_multiply
from verify_r20 import matrices, symbasis, groups, J, g, h, j, GAMMA, TOL
ROOT=Path(__file__).resolve().parent.parent

def exact_n4_lower():
    # Exact rational complex characteristic polynomial for the N=4 sector, using SymPy's integer arithmetic.
    import sympy as sp
    N=4; d=16; rot=lambda a:((a<<1)&15)|(a>>3)
    seen=set(); orbits=[]; y=sp.symbols('y')
    for a in range(d):
        if a in seen: continue
        o=[a]; b=rot(a)
        while b!=a: o.append(b); b=rot(b)
        orbits.append(o); seen.update(o)
    polynomials=[]
    for k in range(N):
        z=sp.I**k; valid=[o for o in orbits if z**len(o)==1]; reps={o[0]:i for i,o in enumerate(valid)}; H=sp.zeros(len(valid))
        for c,o in enumerate(valid):
            a=o[0]; zz=[1-2*((a>>i)&1) for i in range(N)]
            H[c,c]=-sum(3*zz[i]*zz[(i+1)%N]+2*zz[i] for i in range(N))
            for r,b in enumerate(o):
                for i in range(N):
                    if b^(1<<i) in reps: H[reps[b^(1<<i)],c]-=5*z**(-r)
        p=sp.factor(H.charpoly(y).as_expr()); polynomials.append(str(p))
        assert (p.subs(y,0)==0)==(k in (1,2,3))
    return {'N':4,'exact_sector_polynomials':polynomials,'common_zero_momenta':[1,2,3]}

def gram_gksl_check():
    N=4; beta=.4; H,T,fs=matrices(N); E,V,k,_,_=symbasis(H,T,N); d=len(E); delta=E[:,None]-E[None,:]
    f0=[V.conj().T@f@V for f in fs]; Q=sum((f*np.exp(beta*delta/4))@(f*np.exp(-beta*delta/4)) for f in f0)
    V2=V.copy()
    for eg in groups(E):
        for p in sorted(set(k[eg])):
            ids=eg[k[eg]==p]; _,U=eigh(Q[np.ix_(ids,ids)]); V2[:,ids]=V[:,ids]@U
    f=[V2.conj().T@x@V2 for x in fs]; Q=sum((x*np.exp(beta*delta/4))@(x*np.exp(-beta*delta/4)) for x in f); qq=np.diag(Q).real
    K=(k[:,None]-k[None,:])%N
    joint=[]; gg=groups(delta.ravel())
    for group in gg:
        a0,b0=np.unravel_index(group,(d,d)); mu=float(delta[a0[0],b0[0]])
        for mom in sorted(set(K[a0,b0])):
            sel=K[a0,b0]==mom; a,b=a0[sel],b0[sel]
            if abs(mu)>TOL: joint.append((len(a),mu,int(mom),a,b))
    M,mu,mom,a,b=max(joint,key=lambda z:z[0]); assert M>1
    C=GAMMA*(np.diag((qq[a]+qq[b])/2)-N*sum(x[np.ix_(a,a)]*x[np.ix_(b,b)].T for x in f[:2])); C=(C+C.conj().T)/2
    basis=[]
    for m,n in zip(a,b):
        X=np.zeros((d,d),complex); X[m,n]=1; basis.append(X)
    gram=np.zeros((M,M),complex)
    for F in f:
        Fm=F*np.exp(-beta*delta/4); Fp=F*np.exp(beta*delta/4)
        B=np.stack([(Fm@X-X@Fp).ravel() for X in basis],axis=1)
        gram+=GAMMA/2*(B.conj().T@B)
    gramerr=float(np.max(np.abs(gram-C)))
    # Independent physical GKSL generator in vectorized form; uses no derived block matrix.
    Id=eye(d,format='csr',dtype=complex)
    superop=csr_matrix(np.diag((1j*delta).ravel(order='F')))
    for F in f:
        for ids in gg:
            freq=float(delta.ravel()[ids[0]])
            mm,nn=np.unravel_index(ids,(d,d)); L=csr_matrix((F[mm,nn],(mm,nn)),shape=(d,d)); loss=L.conj().T@L
            superop+=GAMMA*np.exp(-beta*freq/2)*(kron(L.T,L.conj().T,format='csr')-.5*kron(Id,loss,format='csr')-.5*kron(loss.T,Id,format='csr'))
    probs=np.exp(-beta*(E-E[0])); probs/=probs.sum(); trans=(probs[:,None]*probs[None,:])**.25
    rng=np.random.default_rng(2103); coeff=rng.normal(size=M)+1j*rng.normal(size=M); coeff/=np.linalg.norm(coeff)
    X0=sum(c*B for c,B in zip(coeff,basis)); B0=X0/trans
    vals=expm_multiply(superop,B0.ravel(order='F'),start=0.,stop=.7,num=4)
    errs=[]
    for t,y in zip(np.linspace(0,.7,4),vals):
        Y=y.reshape((d,d),order='F')*trans; target=np.zeros((d,d),complex); target[a,b]=expm(t*(1j*mu*np.eye(M)-C))@coeff
        errs.append(float(np.linalg.norm(Y-target)))
    assert gramerr<1e-10 and max(errs)<1e-9
    return {'N':N,'beta':beta,'mu':mu,'momentum':mom,'block_dimension':M,'gram_formula_max_error':gramerr,'direct_GKSL_time_max_error':max(errs),'times':[0.,.7/3,1.4/3,.7]}

def eth_check(N):
    H,T,fs=matrices(N); E,V,k,_,_=symbasis(H,T,N); d=len(E); beta=.4
    p=np.exp(-beta*(E-E[0])); p/=p.sum(); e=float(p@E); shell=np.abs(E-e)<=1.
    X=V.conj().T@fs[0]@V; Z=V.conj().T@fs[1]@V; Y=1j*X@Z
    ops=[A-np.dot(p,np.diag(A)).real*np.eye(d) for A in (X,Y,Z)]
    basis_max=float(max(np.sqrt(sum(np.diag(A).real**2 for A in ops))[shell],default=0.))
    maxupper=0.; max_group=0; filter_error=0.; filter_bound_slack=1e9; eta_min=None
    for kk in range(N):
        ids=np.flatnonzero(shell&(k==kk))
        if not len(ids): continue
        es=E[ids]; gr=groups(es); de=es[:,None]-es[None,:]
        same=np.zeros((len(ids),len(ids)),bool)
        for u in gr: same[np.ix_(u,u)]=True
        opsk=[A[np.ix_(ids,ids)] for A in ops]
        for u in gr:
            max_group=max(max_group,len(u)); upper=np.sqrt(sum(np.linalg.norm(A[np.ix_(u,u)],2)**2 for A in opsk))
            maxupper=max(maxupper,float(upper))
        if np.any(~same):
            gap=float(np.min(np.abs(de[~same]))); eta=gap/5; eta_min=eta if eta_min is None else min(eta_min,eta)
            for A in opsk:
                G=np.exp(-.5*(de/eta)**2)*A; pin=same*A
                err=float(np.linalg.norm(G-pin,2)); bound=float(np.linalg.norm(A,'fro')*np.exp(-.5*(gap/eta)**2))
                filter_error=max(filter_error,err); filter_bound_slack=min(filter_bound_slack,bound-err)
    assert basis_max<=maxupper+1e-9 and filter_bound_slack>=-1e-8
    return {'N':N,'beta':beta,'energy_shell_half_width':1.,'states':int(shell.sum()),'one_site_common_basis_lower':basis_max,'all_vectors_in_joint_eigenspaces_upper_diagnostic':maxupper,'max_joint_eigenspace_dim':max_group,'gaussian_filter_max_error':filter_error,'filter_bound_slack':filter_bound_slack,'eta_min':eta_min}

def gate_check(N):
    H,T,fs=matrices(N); d=len(H); Hx=-g*sum(fs[::2]); Hz=H-Hx
    ez=np.diag(Hz).real; assert np.max(np.abs(Hz-np.diag(ez)))<1e-13
    M=np.linalg.matrix_power(T,N//2); E,V=eigh(H); Ex,Vx=eigh(Hx)
    jz=2*abs(J)+abs(h); C=abs(g)*jz*jz+2*g*g*jz/3
    energy_C=10*j*C
    out=[]
    for dt in [.2,.1,.05,.025]:
        D=np.exp(-1j*dt*ez/2); W=D[:,None]*((Vx*np.exp(-1j*dt*Ex))@Vx.conj().T)*D[None,:]
        exact=(V*np.exp(-1j*dt*E))@V.conj().T
        err=float(np.linalg.norm(W-exact,2)); drift=float(np.linalg.norm(W.conj().T@H@W-H,2)/N)
        r=3; Wr=np.linalg.matrix_power(W,r); UF=M@Wr
        holo=float(np.linalg.norm(UF@UF-np.linalg.matrix_power(W,2*r),2))
        assert err<=N*C*dt**3+1e-9 and drift<=energy_C*dt**3+1e-9 and holo<1e-9
        out.append({'delta':dt,'global_gate_step_error':err,'global_step_bound':N*C*dt**3,'energy_density_drift_norm':drift,'volume_uniform_energy_bound':energy_C*dt**3,'two_cycle_holonomy_error':holo})
    return {'N':N,'energy_C':energy_C,'steps':out}

if __name__=='__main__':
    assert (ROOT/'BLUEPRINT_R21.md').exists() and (ROOT/'figures/r21_gate_blueprint.pdf').exists()
    r={'status':'PASS','environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__},'exact_n4':exact_n4_lower(),'gram_and_GKSL':gram_gksl_check(),'ETH':[eth_check(n) for n in [4,6,8]],'digital_gate':[gate_check(n) for n in [4,6,8]]}
    (ROOT/'results'/'verification_r21_extra.json').write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps(r,indent=2))
