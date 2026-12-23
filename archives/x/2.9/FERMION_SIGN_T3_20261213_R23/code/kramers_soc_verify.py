#!/usr/bin/env python3
"""Independent finite-Fock, Kramers, and two-slice positivity verification.
Only standard NumPy/SciPy; deterministic seed.  Includes spin mixing and non-Abelian SU(2) flux.
"""
import numpy as np, itertools, json, argparse, pathlib
from scipy.linalg import expm, eigh
from numpy.linalg import slogdet, eigvalsh

SX=np.array([[0,1],[1,0]],dtype=complex)
SY=np.array([[0,-1j],[1j,0]],dtype=complex)
SZ=np.diag([1.,-1.]).astype(complex)
J2=np.array([[0.,1.],[-1.,0.]],dtype=complex)

def link(angle,pauli):
    return np.cos(angle)*np.eye(2)+1j*np.sin(angle)*pauli

def make_kinetic(dims=(2,2),angles=(.43,-.31,.26),twist=(-1,1,1),t=(.62,.47,.35),mu=.19):
    n=int(np.prod(dims)); nr=2*n
    K=np.eye(nr,dtype=complex)*(-mu)
    mats=[link(angles[0],SX),link(angles[1],SY),link(angles[2],SZ)]
    for c in itertools.product(*[range(L) for L in dims]):
        x=np.ravel_multi_index(c,dims)
        for a,L in enumerate(dims):
            cc=list(c); cc[a]=(cc[a]+1)%L
            y=np.ravel_multi_index(tuple(cc),dims)
            q=twist[a] if c[a]==L-1 else 1
            block=-t[a]*q*mats[a]
            K[2*x:2*x+2,2*y:2*y+2]+=block
            K[2*y:2*y+2,2*x:2*x+2]+=block.conj().T
    return K

def free_fock(K):
    d=K.shape[0]; size=1<<d
    H=np.zeros((size,size),dtype=complex)
    for s in range(size):
        for j in range(d):
            if not (s>>j)&1:continue
            st=s ^ (1<<j)
            sj=(-1)**((s&((1<<j)-1)).bit_count())
            for i in range(d):
                if (st>>i)&1:continue
                sn=st|(1<<i)
                si=(-1)**((st&((1<<i)-1)).bit_count())
                H[sn,s]+=K[i,j]*si*sj
    return H

def diag_interaction(n,U):
    D=np.zeros(1<<(2*n))
    for s in range(len(D)):
        for x in range(n):
            up=(s>>(2*x))&1
            dn=(s>>(2*x+1))&1
            D[s]-=U[x]*(up-.5)*(dn-.5)
    return D

def det_weight(K,U,beta,M,fields):
    n=len(U); tau=beta/M; lam=np.sqrt(tau*U)
    E=expm(-tau*K)
    B=np.eye(2*n,dtype=complex)
    for j in range(M):
        d=np.repeat(np.exp(lam*fields[j]),2)
        B=E @ (d[:,None]*B)
    det=np.linalg.det(np.eye(2*n)+B)
    W=np.exp(-np.sum(lam[None,:]*fields))*det
    return det,W

def potential(K,U,beta,M,vec):
    n=len(U); phi=vec.reshape((M,n))
    det,W=det_weight(K,U,beta,M,phi)
    if abs(det.imag)>1e-7 or W.real<=0:
        raise ValueError((det,W))
    return .5*np.dot(vec,vec)-np.log(W.real)

def hessian_fd(f,x,h=1e-4):
    d=len(x); H=np.zeros((d,d)); f0=f(x)
    for a in range(d):
        e=np.eye(d)[a]*h
        H[a,a]=(f(x+e)-2*f0+f(x-e))/h**2
        for b in range(a):
            g=np.eye(d)[b]*h
            H[a,b]=H[b,a]=(f(x+e+g)-f(x+e-g)-f(x-e+g)+f(x-e-g))/(4*h*h)
    return H

def main():
    out={}; rng=np.random.default_rng(20261119)
    K=make_kinetic(); n=4; beta=.61; U=np.array([.55,.68,.44,.61]); M=2
    T=np.kron(np.eye(n),J2)
    out['model']='4-site 2D torus with noncommuting SU(2) Peierls links, spin mixing, charge HS'
    out['K_hermiticity_error']=float(np.max(np.abs(K-K.conj().T)))
    out['K_kramers_error']=float(np.max(np.abs(K-T@K.conj()@T.conj().T)))
    ux=link(.43,SX);uy=link(-.31,SY)
    W=ux@uy@ux.conj().T@uy.conj().T
    out['nonabelian_plaquette_half_trace_real']=float(np.trace(W).real/2)
    out['nonabelian_commutator_norm']=float(np.linalg.norm(ux@uy-uy@ux))
    out['topological_twist_x']=-1
    taus=[]
    for MM in (1,2,3,5):
        for j in range(6):
            phi=rng.normal(size=(MM,n))
            d,w=det_weight(K,U,beta,MM,phi)
            taus.append((MM,float(d.real),float(abs(d.imag)),float(w.real)))
    out['det_tests']=taus
    assert out['K_hermiticity_error']<1e-12 and out['K_kramers_error']<1e-12
    assert all(row[1]>0 and row[2]<1e-9 and row[3]>0 for row in taus)
    E=expm(-beta/M*K); lam=np.sqrt(beta/M*U)
    one=np.eye(2*n,dtype=complex)
    # Config-wise Fock check and direct discrete HS 2^8 sum.
    H0=free_fock(K)
    di=diag_interaction(n,U)
    F=eigh(H0)
    Fkin=(F[1]*np.exp(-beta/M*F[0]))@F[1].conj().T
    pf=np.linalg.matrix_power(Fkin@np.diag(np.exp(-beta/M*di)),M)
    zf=np.trace(pf).real
    out['mean_total_particle_number_Fock']=float(sum(state.bit_count()*pf[state,state] for state in range(len(pf))).real/zf)
    alpha=np.arccosh(np.exp(beta/M*U/2))
    discrete=0.
    weights=[]
    for signs in itertools.product((-1,1),repeat=n*M):
        S=np.array(signs).reshape(M,n)
        B=np.eye(2*n,dtype=complex)
        for j in range(M):
            d=np.repeat(np.exp(alpha*S[j]),2)
            B=E@(d[:,None]*B)
        wd=np.exp(-np.sum(alpha[None,:]*S))*np.linalg.det(np.eye(2*n)+B)
        discrete+=wd.real
        weights.append(wd.real)
    zd=discrete/(2**(n*M))*np.exp(-beta*np.sum(U)/4)
    out['Z_M_Fock']=float(zf);out['Z_M_discrete_HS']=float(zd)
    out['Z_M_relative_error']=float(abs(zf-zd)/zf)
    out['discrete_min_integrand']=float(min(weights))
    assert out['Z_M_relative_error']<2e-12
    # Direct fixed Gaussian field, fermion Fock trace exact test.
    ph=rng.normal(size=(M,n))
    lf=np.sqrt(beta/M*U)
    P=np.eye(1<<(2*n),dtype=complex)
    for j in range(M):
        dv=[]
        for state in range(1<<(2*n)):
            dv.append(np.exp(np.sum(lf*ph[j]*(np.array([((state>>(2*x))&1)+((state>>(2*x+1))&1) for x in range(n)])-1))))
        P=Fkin@(np.array(dv)[:,None]*P)
    zfixed=np.trace(P)
    det,w=det_weight(K,U,beta,M,ph)
    out['fixed_Gaussian_Fock_trace']=float(zfixed.real)
    out['fixed_Gaussian_det_trace']=float(w.real)
    out['fixed_Gaussian_relerr']=float(abs(zfixed-w)/abs(zfixed))
    assert out['fixed_Gaussian_relerr']<2e-12
    # Positive Cauchy-Binet twice-time determinantal expansion, 8 orbitals.
    flds=rng.normal(size=(2,n))
    d1=np.repeat(np.exp(lam*flds[0]),2)
    d2=np.repeat(np.exp(lam*flds[1]),2)
    lhs=np.linalg.det(np.eye(2*n)+E@np.diag(d2)@E@np.diag(d1)).real
    minors=0.
    sets=[tuple(comb) for k in range(2*n+1) for comb in itertools.combinations(range(2*n),k)]
    grouped={k:[s for s in sets if len(s)==k] for k in range(2*n+1)}
    for k in range(2*n+1):
        for S in grouped[k]:
            for R in grouped[k]:
                minor=1. if not k else np.linalg.det(E[np.ix_(S,R)])
                minors+=abs(minor)**2*np.prod(d1[list(S)])*np.prod(d2[list(R)])
    out['M2_minor_det']=float(lhs)
    out['M2_minor_sum']=float(minors)
    out['M2_minor_relerr']=float(abs(lhs-minors)/lhs)
    assert out['M2_minor_relerr']<1e-10
    hess=[]
    for j in range(3):
        v=rng.normal(size=M*n)
        H=hessian_fd(lambda x: potential(K,U,beta,M,x),v)
        eig=eigvalsh(H)
        hess.append({'min':float(min(eig)),'max':float(max(eig))})
        assert min(eig)>1-beta*max(U)-1e-4 and max(eig)<1+1e-4
    out['hessian_tests']=hess
    out['curvature_lower_certified']=float(1-beta*max(U))
    out['curvature_upper_certified']=1.0
    # 3D torus 2x2x2, SU(2) matrices noncommute in all spatial directions.
    K3=make_kinetic((2,2,2),twist=(-1,1,-1));T3=np.kron(np.eye(8),J2)
    out['3D_kramers_error']=float(np.max(np.abs(K3-T3@K3.conj()@T3.conj().T)))
    U3=.47*np.ones(8)
    ds=[]
    for MM in (1,2,3,5):
        for _ in range(6):
            d,w=det_weight(K3,U3,.79,MM,rng.normal(size=(MM,8)))
            ds.append([MM,float(d.real),float(abs(d.imag)),float(w.real)])
    out['3D_min_real_det']=min(row[1] for row in ds)
    out['3D_max_imag_det']=max(row[2] for row in ds)
    out['3D_det_tests']=ds
    assert out['3D_kramers_error']<1e-12 and out['3D_max_imag_det']<1e-8 and out['3D_min_real_det']>0
    print(json.dumps(out,indent=2))
    p=pathlib.Path(__file__).resolve().parent.parent/'results'/'kramers_soc_20261119.json'
    p.write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
