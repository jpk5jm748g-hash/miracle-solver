"""Independent finite Fock-space verification, ordinary NumPy/SciPy; no external solver."""
import itertools as it, json, platform, numpy as np, scipy
from scipy.linalg import expm, eigh
from numpy.polynomial.legendre import leggauss

def sector(n,p=None,q=None,k=None):
    if k is not None:
        return [sum(1<<i for i in s) for s in it.combinations(range(2*n),k)]
    return [sum(1<<(2*i) for i in s)+sum(1<<(2*j+1) for j in r)
            for s in it.combinations(range(n),p) for r in it.combinations(range(n),q)]
def fock(K, U, states):
    n=len(U); ids={s:i for i,s in enumerate(states)}
    A=np.zeros((len(states),len(states)),complex)
    V=np.zeros(len(states))
    for j,s in enumerate(states):
        V[j]=sum(U[x] for x in range(n) if (s>>(2*x))&3==3)
        for b in range(2*n):
            if not (s>>b&1): continue
            A[j,j]+=K[b,b]
            for a in range(2*n):
                if (s>>a&1) or abs(K[a,b])==0:continue
                lo,hi=sorted((a,b)); mask=((1<<(hi-lo-1))-1)<<(lo+1)
                z=s^(1<<a)^(1<<b)
                if z in ids:A[ids[z],j]+=(-1)**((s&mask).bit_count())*K[a,b]
    assert np.max(abs(A-A.conj().T),initial=0)<1e-12
    return A,V

def test_witness():
    rng=np.random.default_rng(1801); out=[]
    sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.]); J=np.kron(np.eye(3),np.array([[0,1],[-1,0]]))
    for beta,U in [(.25,np.array([4.,0.,1.])),(.8,np.array([8.,6.,9.])),(1.4,np.array([9.,2.,0.]))]:
        K=np.zeros((6,6),complex)
        for x in range(3): K[2*x:2*x+2,2*x:2*x+2]=rng.uniform(-.5,.5)*np.eye(2)
        for x,y in [(0,1),(1,2),(0,2)]:
            v=rng.normal(size=4)*.3; A=v[0]*np.eye(2)+1j*(v[1]*sx+v[2]*sy+v[3]*sz)
            K[2*x:2*x+2,2*y:2*y+2]=A; K[2*y:2*y+2,2*x:2*x+2]=A.conj().T
        assert np.max(abs(J@K.conj()@J.conj().T-K))<1e-12
        st=sector(3,k=2); A,V=fock(K,U,st); E=expm(-beta*K)
        free=expm(-beta*A); G=expm(-beta*(A+np.diag(V)))
        R=expm(-beta*A/2); sliced=R@np.diag(np.exp(-beta*V))@R
        c=sum(U[x]*np.linalg.norm(E[2*x:2*x+2,2*x:2*x+2],'fro')**2/2 for x in range(3))
        err=abs(c-np.dot(V,free.diagonal()).real)
        w=np.dot(V,G.diagonal()).real-c
        bound=beta*np.exp(-beta*(2*np.linalg.norm(K,2)+max(U)))*np.sum(U**2)
        ws=np.dot(V,sliced.diagonal()).real-c
        assert err<1e-9 and w<=-bound*(1-1e-8) and ws<0
        out.append(dict(beta=beta,U=U.tolist(),free_identity_error=float(err),witness=float(w),certified_negative_upper=float(-bound),symmetric_slice_witness=float(ws)))
    return out

def ring4():
    N=4; K=np.zeros((2*N,2*N),complex); U=np.array([8.,7.,9.,6.]); beta=.7
    for x in range(N): K[2*x:2*x+2,2*x:2*x+2]=np.diag([-.3+.07*x,-.3+.07*x])
    for x,y,t,phi in [(0,1,.7,.2),(1,2,.55,.3),(2,3,.6,-.35),(3,0,.65,np.pi+.2)]:
        for s in range(2):
            a,b=2*x+s,2*y+s; K[a,b]=-t*np.exp(1j*(1-2*s)*phi); K[b,a]=K[a,b].conjugate()
    return K,U,beta

def block_cut(K, blocks):
    owner={i:b for b,L in enumerate(blocks) for i in L}; K0=K.copy()
    for i in range(len(K)):
        for j in range(len(K)):
            if owner[i//2]!=owner[j//2]:K0[i,j]=0
    return K0

def block_coeff(K,U,beta):
    n=len(U); w=np.zeros((n+1,n+1)); mats={}
    for p,q in it.product(range(n+1),repeat=2):
        st=sector(n,p,q); A,V=fock(K,U,st); h=A+np.diag(V); v=eigh(h,eigvals_only=True)
        w[p,q]=np.exp(-beta*v).sum()
    return w

def convolve(a,b):
    c=np.zeros((a.shape[0]+b.shape[0]-1,a.shape[1]+b.shape[1]-1))
    for i,j in it.product(range(a.shape[0]),range(a.shape[1])):
        c[i:i+b.shape[0],j:j+b.shape[1]]+=a[i,j]*b
    return c

def verify_block(K,U,beta,blocks,p,q,integrate=False):
    n=len(U); K0=block_cut(K,blocks); st=sector(n,p,q); A,V=fock(K,U,st); A0,V0=fock(K0,U,st); H=A+np.diag(V); H0=A0+np.diag(V0); T=A-A0
    ev=eigh(H,eigvals_only=True); ev0=eigh(H0,eigvals_only=True); Z=np.exp(-beta*ev).sum(); Z0=np.exp(-beta*ev0).sum()
    coeff=np.array([[1.]])
    for block in blocks:
        ids=[2*x+s for x in block for s in (0,1)]; coeff=convolve(coeff,block_coeff(K[np.ix_(ids,ids)],U[block],beta))
    conv=float(abs(coeff[p,q]-Z0)/Z0); gap=float(np.log(Z/Z0)); B=float(np.linalg.norm(T,2)); assert conv<1e-10 and -1e-10<=gap<=beta*B+1e-9
    G0=expm(-beta*H0)/Z0; rho=expm(-beta*H)/Z
    Et0=float(np.trace(G0@T).real); Et=float(np.trace(rho@T).real); D0=beta*Et0+gap; D1=-beta*Et-gap
    assert abs(Et0)<1e-10 and D0>=-1e-10 and D1>=-1e-10 and D0+D1<=2*beta*B+1e-9
    out=dict(sites=n,p=p,q=q,sector_dim=len(st),beta=beta,Umax=float(max(U)),Z=float(Z),Z_block=float(Z0),block_convolution_relative_error=conv,log_ratio=gap,beta_boundary_norm=float(beta*B),reference_to_exact_KL=float(D0),exact_to_reference_KL=float(D1),boundary_expectation_reference=Et0)
    if integrate:
        nodes,ws=leggauss(24); nodes=(nodes+1)/2; ws=ws/2; integ=0.; maxratio=0.
        for s,w in zip(nodes,ws):
            es,vec=eigh(H0+s*T); X=abs(vec.conj().T@T@vec)**2
            for u,v in zip(nodes,ws):
                y=beta**2*np.sum(X*np.exp(-beta*((1-u)*es[:,None]+u*es[None,:])))
                integ+=w*v*(1-s)*y; maxratio=max(maxratio,float(y/Z))
        rel=abs(Z0+integ-Z)/Z; assert rel<1e-10 and maxratio<=beta**2*B**2+1e-9
        out.update(interpolation_relative_error=float(rel),max_sampled_hessian_integrand_over_Z=float(maxratio),bound_integrand_over_Z=float(beta**2*B**2))
    return out

def torus8():
    n=8; K=np.zeros((16,16),complex); U=np.array([7.+.2*i for i in range(n)]); edges=set()
    coords=list(it.product(range(2),repeat=3)); idx={x:i for i,x in enumerate(coords)}
    for x in coords:
        i=idx[x]
        for a in range(3):
            y=list(x); y[a]^=1; j=idx[tuple(y)]; key=tuple(sorted((i,j)))
            if key in edges:continue
            edges.add(key); phase=.17*(a+1)*(i+1)+(np.pi if a==0 else 0.)
            for s in (0,1): K[2*i+s,2*j+s]=-.44*np.exp(1j*(1-2*s)*phase); K[2*j+s,2*i+s]=K[2*i+s,2*j+s].conjugate()
    return K,U,.42,[[0,1,2,3],[4,5,6,7]]

def verify_two_slice():
    n=2; beta=1.2; tau=beta/2; U=np.array([7.,9.]); q=np.exp(-tau*U)
    Ku=np.array([[-.4,-.8+.25j],[-.8-.25j,.2]])
    Kd=np.array([[.6,-.55-.1j],[-.55+.1j,-.15]])
    K=np.zeros((4,4),complex); K[::2,::2]=Ku; K[1::2,1::2]=Kd
    st=list(range(16)); A,V=fock(K,U,st); T=expm(-tau*A)@np.diag(np.exp(-tau*V)); direct=np.trace(T@T).real
    bases=list(it.combinations(range(2*n),n)); Ams=[np.concatenate([np.eye(n),expm(-tau*Kj)],axis=1) for Kj in (Ku,Kd)]
    w=[{B:float(abs(np.linalg.det(Am[:,B]))**2) for B in bases} for Am in Ams]
    z=np.r_[1/q,np.ones(n)]; pen=np.r_[q,q]; states=list(it.product(bases,repeat=2)); index={s:i for i,s in enumerate(states)}
    def bare(s,B): return w[s][B]*np.prod(z[list(B)])
    weights=np.array([bare(0,B)*bare(1,C)*np.prod(pen[list(set(B)&set(C))]) for B,C in states]); calc=np.prod(q)*weights.sum(); pi=weights/weights.sum()
    L=np.zeros((len(states),len(states)))
    for i,pair in enumerate(states):
        for spin in (0,1):
            B=pair[spin]; C=pair[1-spin]
            for u in B:
                r=set(B)-{u}; poss=[tuple(sorted(r|{v})) for v in range(2*n) if v not in r]
                vals=np.array([bare(spin,X) for X in poss]); vals/=vals.sum()
                for X,val in zip(poss,vals):
                    if X==B:continue
                    p=list(pair); p[spin]=X; j=index[tuple(p)]
                    L[i,j]+=val/(pen[u] if u in C else 1.)
    L-=np.diag(L.sum(axis=1)); detailed=float(np.max(abs(pi[:,None]*L-pi[None,:]*L.T)))
    S=-np.sqrt(pi)[:,None]*L/np.sqrt(pi)[None,:]; gap=float(eigh((S+S.T)/2,eigvals_only=True)[1]); err=float(abs(calc-direct)/direct)
    assert err<1e-12 and detailed<1e-12 and gap>=1-1e-9
    return dict(sites=n,beta=beta,U=U.tolist(),states=len(states),Fock_Z2=float(direct),basis_pair_Z2=float(calc),relative_error=err,detailed_balance_error=detailed,continuous_time_gap=gap,penalty_min=float(min(q)))

if __name__=='__main__':
    K,U,b=ring4(); report={'status':'PASS','backend':'local CPU, no external solver','python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'witness':test_witness(),'block_ring':verify_block(K,U,b,[[0,1],[2,3]],1,2,True)}
    A,V=fock(K,U,sector(4,1,1)); Z11=np.exp(-b*eigh(A+np.diag(V),eigvals_only=True)).sum(); Z10=np.trace(expm(-b*K[::2,::2])).real; Z01=np.trace(expm(-b*K[1::2,1::2])).real
    assert Z11<Z10*Z01 and abs(Z10-Z01)<1e-12
    report['fugacity_gram']={'Z11':float(Z11),'Z10_Z01':float(Z10*Z01),'determinant':float(Z11-Z10**2)}
    K,U,b,blocks=torus8(); report['block_torus']=verify_block(K,U,b,blocks,2,1)
    report['two_slice']=verify_two_slice()
    print(json.dumps(report,indent=2))
