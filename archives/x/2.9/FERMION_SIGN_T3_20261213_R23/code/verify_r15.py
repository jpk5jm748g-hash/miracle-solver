"""R15: interval masses, cyclic column counting, full-field histogram sampling.
Small exact-enumeration count oracle; NOT Chen--Liu implementation.
"""
import itertools as it, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.special import ndtr
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad
RNG=np.random.default_rng(151127)

def moments(lam, lo, hi):
    return np.array([np.exp((k*k-k)*lam*lam/2)*(ndtr(hi-k*lam)-ndtr(lo-k*lam)) for k in range(3)])

def fock(T):
    n=T.shape[0]; occ=[[i for i in range(n) if s>>i&1] for s in range(1<<n)]
    F=np.zeros((1<<n,1<<n),complex)
    for i,a in enumerate(occ):
        for j,b in enumerate(occ):
            if len(a)==len(b): F[i,j]=np.linalg.det(T[np.ix_(a,b)]) if a else 1
    return F

def fock_box(T, moms):
    M,n=moms.shape[:2]; F=fock(T); A=np.kron(F,F.conj()); P=np.eye(4**n,dtype=complex)
    for l in range(M):
        D=np.ones(4**n)
        for a in range(1<<n):
            for b in range(1<<n):
                D[a*(1<<n)+b]=np.prod([moms[l,x,((a>>x)&1)+((b>>x)&1)] for x in range(n)])
        P=(A*D[None,:])@P
    tr=np.trace(P); assert abs(tr.imag)<1e-8*max(1,abs(tr.real)); return tr.real

def cyclic_columns(Ts):
    M=len(Ts); n=len(Ts[0]); m=M*n; C=np.eye(m,dtype=complex); B=np.zeros_like(C)
    if M==1:
        C+=Ts[0]; B[:]=Ts[0]
    else:
        for l in range(M):
            rows=slice(((l+1)%M)*n,((l+1)%M+1)*n); cols=slice(l*n,(l+1)*n)
            W=Ts[l]*(1 if l==M-1 else -1); C[rows,cols]+=W; B[rows,cols]=W
    return C,B

def column_box(T,moms):
    M,n=moms.shape[:2]; m=M*n
    mu=moms[:,:,1]/moms[:,:,0]; g=moms[:,:,2]*moms[:,:,0]/moms[:,:,1]**2-1
    assert g.min()>-1e-10; g=np.maximum(g,0).ravel()
    C,B=cyclic_columns([T*mu[l][None,:] for l in range(M)])
    total=0.
    for bits in it.product([0,1],repeat=m):
        sel=np.array(bits,dtype=bool); A=C.copy(); A[:,sel]=B[:,sel]
        total+=abs(np.linalg.det(A))**2*np.prod(g[sel])
    return total*np.prod(moms[:,:,0])

def field_weight(T,lam,xi):
    M,n=lam.shape; P=np.eye(n,dtype=complex)
    for l in range(M): P=(T*np.exp(lam[l]*xi[l]-lam[l]**2/2)[None,:])@P
    return abs(np.linalg.det(np.eye(n)+P))**2

def quadrature(T,lam,boxes,order=11):
    z,w=leggauss(order); grid=[]; ww=[]
    for a,b in boxes:
        x=(a+b)/2+(b-a)/2*z; q=w*(b-a)/2*np.exp(-x*x/2)/np.sqrt(2*np.pi)
        grid.append(x); ww.append(q)
    out=0.
    for ind in it.product(range(order),repeat=lam.size):
        v=np.array([grid[j][i] for j,i in enumerate(ind)]).reshape(lam.shape)
        out+=np.prod([ww[j][i] for j,i in enumerate(ind)])*field_weight(T,lam,v)
    return out

def main():
    errors=[]; closure=[]
    for n,M in [(2,1),(2,2),(2,3),(3,2),(3,3)]:
        A=RNG.normal(size=(n,n))+1j*RNG.normal(size=(n,n)); K=(A+A.conj().T)*.28
        beta=1.4; U=RNG.uniform(.4,3.0,n); lam0=np.sqrt(beta/M*U); lam=np.tile(lam0,(M,1)); T=expm(-beta/M*K)@np.diag(np.exp(-lam0**2/2))
        for k in range(4):
            intervals=[(-np.inf,np.inf) if (k==0 or RNG.random()<.25) else tuple(sorted(RNG.uniform(-2.8,3.4,2))) for _ in range(n*M)]
            moms=np.array([moments(l,a,b) for l,(a,b) in zip(lam.ravel(),intervals)]).reshape(M,n,3)
            c=column_box(T,moms); f=fock_box(T,moms)
            err=abs(c-f)/max(abs(f),1e-300); errors.append(err); assert err<2e-9,(n,M,c,f)
        # Nontrivial cyclic product for arbitrary fixed sources.
        Ts=[T*np.exp(RNG.normal(size=n))[None,:] for _ in range(M)]; C,_=cyclic_columns(Ts); P=np.eye(n,dtype=complex)
        for A in Ts: P=A@P
        closure.append(abs(np.linalg.det(C)-np.linalg.det(np.eye(n)+P))/max(1,abs(np.linalg.det(C))))
    # Compare direct numerical integration with interval event count.
    n=2;M=2; K=np.array([[.17,.54+.29j],[.54-.29j,-.33]]); lam0=np.array([.67,.93]); lam=np.tile(lam0,(M,1)); T=expm(-.4*K)@np.diag(np.exp(-lam0**2/2))
    boxes=[(-1.2,.4),(-.7,1.8),(-2.,.8),(.1,1.5)]; moms=np.array([moments(l,*b) for l,b in zip(lam.ravel(),boxes)]).reshape(M,n,3)
    val=column_box(T,moms); direct=quadrature(T,lam,boxes); qerr=abs(val-direct)/val; assert qerr<1e-8
    # Exact histogram and sequential conditioning, all 4^4 cells.
    edges=np.array([-4.,-1.5,0.,1.5,4.]); J=len(edges)-1; d=n*M
    bins=np.array([[moments(l,edges[i],edges[i+1]) for i in range(J)] for l in lam.ravel()]); cube=bins.sum(axis=1)
    def mass(prefix):
        a=cube.copy()
        for j,b in enumerate(prefix): a[j]=bins[j,b]
        return column_box(T,a.reshape(M,n,3))
    levels={():mass(())}
    cons=0.
    for j in range(d):
        for pre in it.product(range(J),repeat=j):
            vals=np.array([mass(pre+(b,)) for b in range(J)])
            cons=max(cons,abs(vals.sum()-levels[pre])/levels[pre]); levels.update({pre+(b,):vals[b] for b in range(J)})
    probs=np.array([levels[k]/levels[()] for k in it.product(range(J),repeat=d)])
    seq=[]
    for k in it.product(range(J),repeat=d):
        seq.append(np.prod([levels[k[:j+1]]/levels[k[:j]] for j in range(d)]))
    tv=.5*np.sum(abs(probs-np.array(seq))); assert cons<1e-10 and tv<1e-10
    # Actual independent samples using cached conditional masses (small-system oracle).
    ns=24000; counts=np.zeros(J**d,int)
    for _ in range(ns):
        pre=()
        for j in range(d):
            ps=np.array([levels[pre+(b,)] for b in range(J)]); pre+= (int(RNG.choice(J,p=ps/ps.sum())),)
        counts[np.ravel_multi_index(pre,(J,)*d)]+=1
    empirical_tv=.5*np.sum(abs(counts/ns-probs)); assert empirical_tv<.08
    # Analytic uniform moment/variation bounds: nearly cancelling local amplitudes.
    max_ratios=[0.,0.]; tested=0
    for l in [0.001,.05,.4,1.,2.5]:
        for c in [0.,.4,1.,-1.,2.]:
            # orthonormal-basis coefficients a,b; cancellation not ill-conditioned.
            a=1/math.sqrt(1+c*c); b=c*a; denom=np.sqrt(np.expm1(l*l));
            def f(t):
                h=np.expm1(l*t-l*l/2)/denom; v=a+b*h; phi=np.exp(-t*t/2)/np.sqrt(2*np.pi)
                hp=l*np.exp(l*t-l*l/2)/denom
                return phi*v*v,phi*(-t*v*v+2*v*b*hp)
            moment=quad(lambda t:t*t*f(t)[0],-18,18,epsabs=1e-9)[0]; variation=quad(lambda t:abs(f(t)[1]),-18,18,epsabs=1e-8,limit=300)[0]
            max_ratios[0]=max(max_ratios[0],moment/(4*(1+l*l)));max_ratios[1]=max(max_ratios[1],variation/(4*np.sqrt(1+l*l)));tested+=1
    assert max(max_ratios)<1
    # Fourier continuation: imbalance sectors versus direct Fock-sector trace.
    from scipy.linalg import eigvalsh
    n=3; M=2; beta=1.3; lam0=np.sqrt(beta/M*np.array([1.7,2.3,3.1])); K=np.array([[.13,-.64+.14j,-.23j],[-.64-.14j,-.21,-.43+.28j],[.23j,-.43-.28j,.07]])
    T=expm(-beta/M*K)@np.diag(np.exp(-lam0**2/2)); lam=np.tile(lam0,(M,1)); moms=np.array([moments(l,-np.inf,np.inf) for l in lam.ravel()]).reshape(M,n,3)
    F=fock(T); A=np.kron(F,F.conj()); P=np.eye(4**n,dtype=complex)
    for l in range(M):
        D=np.array([np.prod([moms[l,x,((a>>x)&1)+((b>>x)&1)] for x in range(n)]) for a in range(1<<n) for b in range(1<<n)])
        P=(A*D[None,:])@P
    coeff=np.array([sum(P[a*(1<<n)+b,a*(1<<n)+b].real for a in range(1<<n) for b in range(1<<n) if a.bit_count()-b.bit_count()==s) for s in range(-n,n+1)])
    Q=2*n+1; angles=2*np.pi*np.arange(Q)/Q; cvals=np.array([column_box(T*np.exp(1j*theta/M),moms) for theta in angles]); rec=np.array([np.mean(cvals*np.exp(-1j*s*angles)) for s in range(-n,n+1)])
    fourier_error=np.max(abs(rec-coeff))/sum(coeff); assert fourier_error<1e-10
    b=0.51; tilted=np.sum(np.exp(b*np.arange(-n,n+1))*coeff); recon=np.sum(np.exp(b*np.arange(-n,n+1))*rec.real); tilt_error=abs(tilted-recon)/tilted; assert tilt_error<1e-10
    # Fully connected 3D torus: nonzero hopping in all directions and boundary twists.
    N=27; dims=(3,3,3); K3=np.zeros((N,N),complex)
    for coord in it.product(range(3),repeat=3):
        a=np.ravel_multi_index(coord,dims)
        for axis in range(3):
            q=list(coord);q[axis]=(q[axis]+1)%3;b0=np.ravel_multi_index(tuple(q),dims)
            amp=-[.67,.82,.53][axis]*np.exp(1j*[.21,.37,-.28][axis])*(-1 if axis in (0,2) and coord[axis]==2 else 1)
            K3[a,b0]+=amp;K3[b0,a]+=amp.conjugate()
    E3=expm(-.27*K3); Ts=[E3*np.exp(RNG.normal(size=N)*.5)[None,:] for _ in range(3)]; C3,_=cyclic_columns(Ts); P3=Ts[2]@Ts[1]@Ts[0]; sd0,ld0=np.linalg.slogdet(C3);sd1,ld1=np.linalg.slogdet(np.eye(N)+P3); torus_err=abs(ld0-ld1)+abs(sd0-sd1); assert torus_err<1e-9
    result=dict(box_cases=len(errors),max_box_fock_relative_error=max(errors),max_cyclic_relative_error=max(closure),quadrature_relative_error=qerr,cell_count=J**d,max_prefix_conservation_relative_error=cons,exact_sequential_TV=tv,independent_samples=ns,empirical_TV=empirical_tv,conditional_bound_cases=tested,max_moment_bound_ratio=max_ratios[0],max_variation_bound_ratio=max_ratios[1],fourier_sector_error=float(fourier_error),fourier_tilt_error=float(tilt_error),torus_27site_cyclic_error=float(torus_err),method='double precision; exhaustive determinant-column oracle only; no Chen--Liu runtime test')
    path=Path(__file__).resolve().parents[1]/'results'/'r15_verification.json';path.write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
if __name__=='__main__':main()
