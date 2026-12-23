#!/usr/bin/env python3
"""Independent 2026-11-24 enhanced 3D static-fermion mixing certificate.
All verification calculations recomputed from spectral free-fermion weights.
No Monte Carlo correctness is inferred from these finite-dimensional tests.
"""
from __future__ import annotations
import argparse, itertools, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.special import expit


def torus_matrix(shape=(3,3,3), hop=.09, flux=(.43,-.32,.21), twists=(-1,1,-1), disorder=6.5):
    shape=tuple(shape); pts=list(itertools.product(*(range(n) for n in shape)))
    ids={q:i for i,q in enumerate(pts)}; N=len(pts)
    T=np.zeros((N,N),dtype=np.complex128)
    for i, point in enumerate(pts):
        for axis in range(3):
            other=list(point); other[axis]=(other[axis]+1)%shape[axis]
            j=ids[tuple(other)]
            if i==j: continue
            arg=flux[axis]/shape[axis]+(.27*point[1]/shape[1] if axis==0 else (.19*point[2]/shape[2] if axis==1 else .31*point[0]/shape[0]))
            hij=-hop*np.exp(1j*arg)*(twists[axis] if point[axis]==shape[axis]-1 else 1)
            T[j,i]+=hij
            T[i,j]+=np.conj(hij)
    ix=np.arange(N)
    Vdiag=disorder*(.68*np.sin(.43*ix)+.32*np.cos(.87*ix))
    K=T+np.diag(Vdiag)
    assert np.linalg.norm(K-K.conj().T)<1e-12
    return K,T,pts,Vdiag


def log_weight(K,U,v,s,beta):
    s=np.asarray(s,dtype=float)
    h=K+np.diag(U*(s-.5))
    eigen=eigh(h,eigvals_only=True)
    C=float(np.dot(v,s)-.5*np.dot(U,s-.5))
    return -beta*C+float(np.logaddexp(0.,-beta*eigen).sum())


def log_odds(K,U,v,s,beta,x):
    a=np.array(s,dtype=int,copy=True)
    a[x]=0; w0=log_weight(K,U,v,a,beta)
    a[x]=1; w1=log_weight(K,U,v,a,beta)
    return w1-w0


def total_distance(p,q,shape):
    return sum(min(abs(p[i]-q[i]),shape[i]-abs(p[i]-q[i])) for i in range(3))


def certificate(K,T,coords,U,beta):
    n=len(U); shape=tuple(max(p[i] for p in coords)+1 for i in range(3))
    normT=float(np.linalg.norm(T,ord=2)); normK=float(np.linalg.norm(K,ord=2))
    ustar=float(max(U)); r=beta*normT/np.pi
    assert 0<r<1
    q=r*r; pref=(beta*ustar)**2/(16*(1-r)**2)
    shell=2*q*(3+q*q)/(1-q)**3
    alpha_geo=pref*shell
    alphas=[]
    for y in range(n):
        a=0.; b=0.
        for x in range(n):
            if x==y: continue
            d=total_distance(coords[x],coords[y],shape)
            hx=beta*beta*U[x]*U[y]/(16*(1-r)**2)*r**(2*d)
            a+=hx
            b+=np.tanh(hx)
        alphas.append((a,b))
    finite_linear=max(a for a,b in alphas)
    finite_tanh=max(b for a,b in alphas)
    Dold=normK+ustar/2
    rold=beta*Dold/np.pi
    old_valid=bool(6*rold**2<1)
    old_alpha=(beta*ustar)**2/(16*(1-rold)**2)*6*rold**2/(1-6*rold**2) if old_valid else None
    return {'norm_hopping_T':normT,'norm_full_K':normK,'beta':beta,'Umax':ustar,
            'r_refined':r,'r_old':rold,'old_certificate_applicable':old_valid,
            'old_alpha':old_alpha,'alpha_refined_geometric':alpha_geo,
            'alpha_finite_linear':finite_linear,'alpha_finite_tanh':finite_tanh,
            'shell_series':shell,'old_D_normK_plus_Uhalf':Dold}


def susceptibility_spectral(K,U,s,beta):
    h=K+np.diag(U*(np.asarray(s)-.5))
    energy,Q=eigh(h)
    f=expit(-beta*energy)
    dE=energy[:,None]-energy[None,:]
    Df=np.zeros_like(dE)
    small=np.abs(dE)<1.e-9
    Df[~small]=(f[:,None]-f[None,:])[~small]/dE[~small]
    ef=(energy[:,None]+energy[None,:])/2
    Df[small]=-beta*expit(-beta*ef[small])*expit(beta*ef[small])
    # chi[x,y] = d^2 (log det(1+exp(-beta h)))/dv_x dv_y
    chi=-beta*np.einsum('xm,ym,yn,xn,mn->xy',Q,np.conj(Q),Q,np.conj(Q),Df,optimize=True)
    chi=np.real_if_close(chi)
    assert np.max(np.abs(np.imag(chi)))<1e-10
    return chi.real


def validate_small_fock():
    """Explicit exact full-Fock construction for N=3, including kinetic CAR signs."""
    n=3; beta=.51; hop=.18
    K=np.array([[1.3,-hop*np.exp(.29j),-hop*np.exp(-.44j)],
                [-hop*np.exp(-.29j),-.9,-hop*np.exp(.23j)],
                [-hop*np.exp(.44j),-hop*np.exp(-.23j),.4]],dtype=complex)
    U=np.array([1.30,1.12,1.42]); v=np.array([-.12,.08,.15]); nf=2*n
    H=np.zeros((1<<nf,1<<nf),dtype=complex)
    for state in range(1<<nf):
        siteocc=[(state>>i)&1 for i in range(n)]
        downs=[(state>>(i+n))&1 for i in range(n)]
        H[state,state]+=sum(v[i]*downs[i]+U[i]*(siteocc[i]-.5)*(downs[i]-.5) for i in range(n))
        for a in range(n):
            for b in range(n):
                if not((state>>b)&1): continue
                tmp=state^(1<<b)
                if (tmp>>a)&1: continue
                s1=(-1)**((state&((1<<b)-1)).bit_count())
                s2=(-1)**((tmp&((1<<a)-1)).bit_count())
                H[tmp|(1<<a),state]+=K[a,b]*s1*s2
    assert np.linalg.norm(H-H.conj().T)<1e-10
    exact=float(np.exp(-beta*eigh(H,eigvals_only=True)).sum())
    logs=[log_weight(K,U,v,s,beta) for s in itertools.product((0,1),repeat=n)]
    from scipy.special import logsumexp
    static=float(np.exp(logsumexp(logs)))
    assert abs(static/exact-1)<1e-13
    return {'n_sites':n,'dimension_fock':int(1<<nf),'Z_Fock':exact,'Z_static':static,
            'relative_error':abs(static/exact-1)}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',default=None)
    opts=parser.parse_args()
    np.random.seed(20261124)
    beta=.65; N=27
    K,T,pts,dis=torus_matrix(disorder=6.5)
    U=np.full(N,1.6); v=np.array([.3*np.sin(.4*i) for i in range(N)])
    cert=certificate(K,T,pts,U,beta)
    assert cert['alpha_refined_geometric']<1
    assert not cert['old_certificate_applicable'],cert
    s=np.random.default_rng(20261124).integers(0,2,size=N)
    shape=(3,3,3); r=cert['r_refined']
    bound_cache={}; max_fraction=0.; observed_max=0.; violations=0
    # one field configuration, all 702 distinct ordered site pairs; independent log weights
    odds_cache={}
    for x in range(N):
        for y in range(N):
            if x==y: continue
            sc=s.copy(); sc[y]=0
            L0=log_odds(K,U,v,sc,beta,x)
            sc[y]=1
            L1=log_odds(K,U,v,sc,beta,x)
            influence=abs(expit(L0)-expit(L1))
            d=total_distance(pts[x],pts[y],shape)
            bd=beta*beta*U[x]*U[y]/(16*(1-r)**2)*r**(2*d)
            max_fraction=max(max_fraction,influence/bd)
            observed_max=max(observed_max,influence)
            if influence>bd+5e-12: violations+=1
    assert violations==0
    # independent spectral divided-difference susceptibility, 27x27
    fractional=np.random.default_rng(20261124).uniform(.15,.85,size=N)
    chi=susceptibility_spectral(K,U,fractional,beta)
    h_bound=beta*beta/(4*(1-r)**2)
    spectral_max_ratio=0.
    for x in range(N):
        for y in range(N):
            if x==y:continue
            d=total_distance(pts[x],pts[y],shape)
            bb=h_bound*r**(2*d)
            spectral_max_ratio=max(spectral_max_ratio,abs(chi[x,y])/bb)
    assert spectral_max_ratio<=1+1e-8
    # central difference check of gradient to disambiguate susceptibility sign/factor
    x,y=0,3;step=2e-5
    def density(s):
        h=K+np.diag(U*(s-.5))
        e,Q=eigh(h)
        return float(np.real(np.sum((np.abs(Q[x,:])**2)*expit(-beta*e))))
    sp=fractional.copy(); sm=fractional.copy(); sp[y]+=step;sm[y]-=step
    actual=(density(sp)-density(sm))/(2*step)
    predicted=-U[y]*chi[x,y]/beta
    finite_diff_error=abs(actual-predicted)
    assert finite_diff_error<5e-8,finite_diff_error
    small=validate_small_fock()
    result={'date':'2026-11-24 KST','model':'3D Falicov-Kimball, mobile up, static down, disordered onsite energies',
            '3d_torus':{'shape':[3,3,3],'N':27,'hopping_amplitude':.09,
                        'twists':[-1,1,-1],'flux':[.43,-.32,.21],
                        'mobile_onsite_min':float(min(dis)),'mobile_onsite_max':float(max(dis)),
                        'down_static_onsite_min':float(min(v)),'down_static_onsite_max':float(max(v)),
                        'offdiagonal_comparisons':N*(N-1),
                        'max_observed_tv_influence':float(observed_max),
                        'max_observed_ratio_to_certified_bound':float(max_fraction),
                        'spectral_susceptibility_max_ratio_to_bound':float(spectral_max_ratio),
                        'density_response_finite_difference_error':float(finite_diff_error),
                        'violations':violations},
            'certificate':cert,'small_CAR':small,
            'claim_scope':'Sign-free static-species local Hubbard, strengthened Dobrushin and FPRAS; not fully mobile two-spin Hubbard'}
    out=Path(opts.output) if opts.output else Path(__file__).resolve().parent.parent/'results'/'refined_dobrushin_20261124.json'
    out.parent.mkdir(parents=True,exist_ok=True)
    out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(result,indent=2,ensure_ascii=False))

if __name__=='__main__': main()
