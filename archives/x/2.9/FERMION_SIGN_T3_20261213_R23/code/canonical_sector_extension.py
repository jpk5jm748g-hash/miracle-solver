#!/usr/bin/env python3
"""Independent tests for balanced canonical HS positivity and repulsive PH duality.
All scalar work is finite-volume numerical, with theorem assumptions checked separately.
"""
import itertools, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.hermite import hermgauss

RESULTS = Path(__file__).resolve().parent.parent / 'results'
RESULTS.mkdir(parents=True, exist_ok=True)

def ring_K(n, t=0.75, theta=0.41):
    K=np.zeros((n,n), complex)
    for i in range(n):
        j=(i+1)%n
        K[j,i]+=-t*np.exp(1j*theta/n)
        K[i,j]+=-t*np.exp(-1j*theta/n)
    assert np.max(abs(K-K.conj().T)) <1e-12
    return K

def subsets(n,p):
    return list(itertools.combinations(range(n),p))

def dgamma(K,p):
    n=len(K); bases=subsets(n,p); inds={S:i for i,S in enumerate(bases)}
    R=np.zeros((len(bases),len(bases)),complex)
    for j,S in enumerate(bases):
        for b in S:
            pre=list(S); i0=pre.index(b); pre.pop(i0)
            for a in range(n):
                if a in pre: continue
                sign=(-1)**(i0+sum(k<a for k in pre))
                T=tuple(sorted(pre+[a])); R[inds[T],j]+=sign*K[a,b]
    return R

def interaction_diag(n,pu,pd,U,sgn):
    return np.array([sgn*sum(U[x]*((x in S)-.5)*((x in T)-.5) for x in range(n))
            for S in subsets(n,pu) for T in subsets(n,pd)], float)

def fock(n,pu,pd,Kup,Kdown,U,sgn=-1, beta=.8,M=2):
    kp=dgamma(Kup,pu); kd=dgamma(Kdown,pd)
    A=np.kron(kp,np.eye(kd.shape[0]))+np.kron(np.eye(kp.shape[0]),kd)
    v=interaction_diag(n,pu,pd,U,sgn)
    H=A+np.diag(v)
    Z=float(np.trace(expm(-beta*H)).real)
    tau=beta/M
    ZM=float(np.trace(np.linalg.matrix_power(expm(-tau*A)@np.diag(np.exp(-tau*v)), M)).real)
    return Z,ZM

def ep(B,p):
    if p==0:return 1.+0.j
    if p==B.shape[0]:return np.linalg.det(B)
    return sum(np.linalg.det(B[np.ix_(S,S)]) for S in subsets(len(B),p))

def integrand_sample(n,p,K,U,beta,M,phi):
    lam=np.sqrt(beta*np.array(U)/M)
    E=expm(-(beta/M)*K)
    B=np.eye(n,dtype=complex)
    for l in range(M):
        D=np.diag(np.exp(lam*phi[l]))
        B=E@D@B
    v=ep(B,p)
    return float(np.exp(-np.sum(lam*phi))*abs(v)**2), v

def integrate_gh(n,p,K,U,beta,M,q=5):
    ghx, ghw=hermgauss(q)
    xx=ghx*np.sqrt(2.)
    ww=ghw/np.sqrt(np.pi)
    out=0.
    for idx in itertools.product(range(q),repeat=n*M):
        wt=np.prod(ww[list(idx)])
        phi=xx[list(idx)].reshape((M,n))
        val,_=integrand_sample(n,p,K,U,beta,M,phi)
        out+=wt*val
    return out*math.exp(-beta*sum(U)/4)

def small_canonical():
    rng=np.random.default_rng(20261119)
    n=3; K=ring_K(n,.68,.71); U=np.array([.52,.81,.63]); beta=.67; M=2
    cases={}
    for p in [1,2]:
        z,zm=fock(n,p,p,K,K.conj(),U,-1,beta,M)
        gh=integrate_gh(n,p,K,U,beta,M,5)
        phi=rng.normal(size=(M,n))
        weight,coeff=integrand_sample(n,p,K,U,beta,M,phi)
        cases[str(p)]={'Z_unsliced':z, 'Z_trotter':zm, 'Z_gh':gh,
                       'relative_gh_trotter':abs(gh-zm)/zm,
                       'random_field_weight':weight,
                       'sample_coefficient_real':coeff.real,
                       'sample_coefficient_imag':coeff.imag}
        assert abs(gh-zm)/zm < 1e-7
        assert weight>=0
    # one more random three-slice example: coefficient need not itself be real
    n=3; M=3; phi=np.array([[1.3,-.8,.2],[-.7,.1,1.4],[.9,1.1,-.5]])
    _,z=integrand_sample(n,1,K,U,beta,M,phi)
    cases['M3_p1_complex_single_spin_coeff']={'real':z.real,'imag':z.imag}
    return cases

def repulsive_check():
    n=4; theta=.51; U=np.array([1.2,.83,1.7,1.04]); beta=.71; M=3
    K=ring_K(n,.62,theta)
    D=np.diag([1,-1,1,-1]);
    assert np.linalg.norm(D@K.T@D+K.T)<1e-12
    p=1
    zrep,zmrep=fock(n,p,n-p,K,K,U,+1,beta,M)
    zatt,zmatt=fock(n,p,p,K,K.conj(),U,-1,beta,M)
    assert abs(zrep-zatt)<1e-9
    assert abs(zmrep-zmatt)<1e-9
    return {'repulsive_Z':zrep,'attractive_PH_Z':zatt,'full_relative':abs(zrep-zatt)/zrep,
            'repulsive_Z_M':zmrep,'attractive_PH_Z_M':zmatt,
            'trotter_relative':abs(zmrep-zmatt)/zmrep,
            'particle_sector':[p,n-p], 'mapped_sector':[p,p], 'theta':theta}

def torus_check():
    L=(2,2,2); N=np.prod(L); K=np.zeros((N,N),complex)
    def enc(x,y,z):return (x*L[1]+y)*L[2]+z
    tvals=[.49,.57,.68]; phases=[.19,-.31,.42]; seam=[-1,1,-1]
    for x in range(L[0]):
      for y in range(L[1]):
       for z in range(L[2]):
        pos=[x,y,z]
        for a in range(3):
            tar=pos.copy();tar[a]=(tar[a]+1)%L[a]
            wrap=pos[a]==L[a]-1
            phase=np.exp(1j*phases[a])* (seam[a] if wrap else 1)
            i=enc(*pos);j=enc(*tar)
            K[j,i]+=-tvals[a]*phase
            K[i,j]+=-tvals[a]*phase.conjugate()
    D=np.diag([(-1)**sum((i//(L[1]*L[2]), (i//L[2])%L[1], i%L[2])) for i in range(N)])
    err1=float(np.linalg.norm(K-K.conj().T))
    err2=float(np.linalg.norm(-D@K.T@D-K.conj()))
    assert max(err1,err2)<1e-12
    return {'sites':int(N),'L':list(L), 'seam':seam, 'axis_hoppings':tvals,
            'kinetic_hermiticity_error':err1,'particle_hole_onebody_error':err2,
            'kinetic_spectral_norm':float(np.linalg.norm(K,2))}

if __name__=='__main__':
    result={'canonical_complex_flux':small_canonical(),
            'repulsive_half_filling_spin_imbalance':repulsive_check(),
            'three_axis_torus':torus_check()}
    path=RESULTS/'canonical_sector_extension.json'
    path.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(result,indent=2))
    print('SAVED',path)

# The second verification below is separately importable and does not alter
# the Fock and Gaussian checks used above.
def canonical_two_slice_hessian(n,p,K,U,beta,phi):
    E=expm(-beta*K/2)
    lam=np.sqrt(beta*np.array(U)/2)
    assert phi.shape==(2,n)
    ss=subsets(n,p)
    weights=[];binary=[]
    for S in ss:
        for T in ss:
            det=np.linalg.det(E[np.ix_(S,T)])
            weight=abs(det)**2*np.exp(np.dot(lam[list(S)],phi[0,list(S)])+
                                         np.dot(lam[list(T)],phi[1,list(T)]))
            weights.append(float(weight))
            binary.append([float(i in S) for i in range(n)]+
                          [float(i in T) for i in range(n)])
    w=np.array(weights);w/=w.sum(); X=np.array(binary)
    ex=w@X
    cov=((X-ex).T*w)@(X-ex)
    lams=np.concatenate([lam,lam]); Hess=np.eye(2*n)-2*(lams[:,None]*cov*lams[None,:])
    direct=ep(E@np.diag(np.exp(lam*phi[1]))@E@np.diag(np.exp(lam*phi[0])),p)
    sum_minor=sum(weights)
    return {'minor_identity_relative_error':float(abs(direct-sum_minor)/abs(direct)),
        'minimum_hessian_eigenvalue':float(np.linalg.eigvalsh(Hess).min()),
        'maximum_hessian_eigenvalue':float(np.linalg.eigvalsh(Hess).max()),
        'certified_lower_bound':float(1-beta*max(U))}

if __name__=='__main__':
    n=3;K=ring_K(n,.68,.71);U=np.array([.52,.81,.63]);beta=.67
    phi=np.array([[1.,-.7,.5],[-.6,1.2,.3]])
    extras={str(p):canonical_two_slice_hessian(n,p,K,U,beta,phi) for p in (1,2)}
    for a in extras.values():
        assert a['minor_identity_relative_error']<1e-12
        assert a['minimum_hessian_eigenvalue']>=a['certified_lower_bound']-1e-12
        assert a['maximum_hessian_eigenvalue']<=1+1e-12
    path=RESULTS/'canonical_curvature_extension.json'
    path.write_text(json.dumps(extras,indent=2)+'\n')
    print('CURVATURE',json.dumps(extras,indent=2))
