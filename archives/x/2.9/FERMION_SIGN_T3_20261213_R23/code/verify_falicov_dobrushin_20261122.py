#!/usr/bin/env python3
"""Standalone finite-size CAR and Dobrushin-bound audit; deterministic seed.
Requires numpy, scipy.  Work with standard Falicov--Kimball Hamiltonian.
"""
import json
import itertools
from pathlib import Path
import numpy as np
from scipy.linalg import eigh

rng = np.random.default_rng(20261122)


def make_K(shape, t, twist=(1,1,1), flux=(0,0,0), chemical=0.):
    """Nearest-neighbor Hermitian Peierls operator on a cubic torus, no onsite interaction."""
    shape=tuple(shape); N=int(np.prod(shape)); coords=list(itertools.product(*[range(v) for v in shape]))
    lookup={r:i for i,r in enumerate(coords)}
    K=np.eye(N, dtype=complex)*chemical
    for a in range(3):
        if shape[a] < 3:
            continue  # avoid doubled parallel edges for tiny directions
        for idx,xyz in enumerate(coords):
            xyz2=list(xyz); xyz2[a]=(xyz2[a]+1)%shape[a]; j=lookup[tuple(xyz2)]
            phase=flux[a]/shape[a]
            if a==0: phase+=.27*xyz[1]/shape[1]
            if a==1: phase+=.19*xyz[2]/shape[2]
            if a==2: phase+=.31*xyz[0]/shape[0]
            aij=-t*np.exp(1j*phase)*(twist[a] if xyz[a]==shape[a]-1 else 1)
            K[j,idx]+=aij
            K[idx,j]+=np.conj(aij)
    return K,coords


def fock_hamiltonian(K, U, v):
    N=len(U); norb=2*N; size=1<<norb
    H=np.zeros((size,size),dtype=complex)
    for state in range(size):
        diagonal=0.
        for x in range(N):
            nu=(state>>x)&1; nd=(state>>(N+x))&1
            diagonal+=v[x]*nd+U[x]*(nu-.5)*(nd-.5)
        H[state,state]+=diagonal
        for y in range(N):
            if (state>>y)&1:
                tmp=state^(1<<y)
                signann=(-1)**((state & ((1<<y)-1)).bit_count())
                for x in range(N):
                    if not ((tmp>>x)&1) and abs(K[x,y])>1e-15:
                        signcre=(-1)**((tmp & ((1<<x)-1)).bit_count())
                        fin=tmp|(1<<x)
                        H[fin,state]+=K[x,y]*signann*signcre
    assert np.linalg.norm(H-H.conj().T)<1e-10
    return H


def logw(K, U, v, s, beta):
    s=np.asarray(s,dtype=float)
    h=K+np.diag(U*(s-.5))
    eig=eigh(h,eigvals_only=True)
    C=np.dot(v,s)-.5*np.dot(U,(s-.5))
    return float(-beta*C+np.logaddexp(0,-beta*eig).sum())


def odds(K,U,v,s,x,beta):
    one=s.copy(); zero=s.copy(); one[x]=1; zero[x]=0
    return logw(K,U,v,one,beta)-logw(K,U,v,zero,beta)


def onebody_rho(K,U,s,beta):
    h=K+np.diag(U*(np.asarray(s)-.5))
    e,V=eigh(h)
    return (V*(1/(1+np.exp(beta*e))))@V.conj().T


def matsubara_derivative(K,U,s,beta,x,y,ncut=100):
    h=K+np.diag(U*(np.asarray(s)-.5)); n=h.shape[0]
    val=0j
    for k in range(-ncut,ncut):
        omega=(2*k+1)*np.pi/beta
        R=np.linalg.inv(1j*omega*np.eye(n)-h)
        val+=(U[y]/beta)*R[x,y]*R[y,x]
    return float(val.real)


def exact_static(K,U,v,beta):
    n=len(U); states=list(itertools.product([0,1],repeat=n))
    lw=np.array([logw(K,U,v,np.array(s),beta) for s in states])
    maxi=lw.max(); ww=np.exp(lw-maxi); probs=ww/ww.sum(); Z=float(np.exp(maxi)*ww.sum())
    return states,Z,probs


def alpha_bound(beta,Umax,D):
    r=beta*D/np.pi
    assert r<1/np.sqrt(6)
    a=(beta*Umax)**2/(16*(1-r)**2)*(6*r*r)/(1-6*r*r)
    return r,a


def verify():
    # Direct independent CAR diagonalization, with nonuniform onsite U and v.
    n=3; beta=.51; t=.18
    K=np.array([[0,-t*np.exp(.29j),-t*np.exp(-.44j)],
                [-t*np.exp(-.29j),0,-t*np.exp(.23j)],
                [-t*np.exp(.44j),-t*np.exp(-.23j),0]], dtype=complex)
    U=np.array([1.30,1.12,1.42]); v=np.array([-.12,.08,.15])
    H=fock_hamiltonian(K,U,v)
    zfock=float(np.exp(-beta*eigh(H,eigvals_only=True)).sum())
    states,zstatic,probs=exact_static(K,U,v,beta)
    assert abs(zfock-zstatic)/zfock < 3e-14
    # Check the telescopic decomposition under pinned-down occupations.
    zpartial=[]
    for i in range(n+1):
        mask=np.array([all(s[j]==0 for j in range(i,n)) for s in states])
        zpartial.append(float(zstatic*probs[mask].sum()))
    telesc=np.prod([zpartial[i]/zpartial[i-1] for i in range(1,n+1)])
    assert abs(zpartial[0]*telesc-zfock)/zfock<3e-14
    # All static configurations: conditional influence and logistic slope bound.
    cmax=0.; bmax=0.
    for x in range(n):
        for y in range(n):
            if x==y: continue
            for s0 in states:
                s=np.array(s0)
                s[y]=0; a=odds(K,U,v,s,x,beta)
                s[y]=1; b=odds(K,U,v,s,x,beta)
                p=lambda r: 1/(1+np.exp(-r))
                cmax=max(cmax,abs(p(a)-p(b)))
                bmax=max(bmax,abs(a-b))
    # Finite-difference / Matsubara resolvent check for a genuinely complex K.
    s=np.array([.2,.8,.3]); x,y=0,1; delta=1e-5
    sa=s.copy(); sb=s.copy(); sa[y]+=delta; sb[y]-=delta
    fd=(onebody_rho(K,U,sa,beta)[x,x].real-onebody_rho(K,U,sb,beta)[x,x].real)/(2*delta)
    mats=matsubara_derivative(K,U,s,beta,x,y,ncut=180)
    assert abs(fd-mats)<3e-8,(fd,mats)
    # A genuine 3D lattice with nonzero 3-axis Peierls hopping and Z2 twists.
    beta3=.65; Umax=1.6; t3=.09
    K3,coords=make_K((3,3,3),t3,(-1,1,-1),(.43,-.32,.21))
    N3=len(coords); U3=np.full(N3,Umax); v3=np.array([.10*np.sin(i) for i in range(N3)])
    D=float(np.linalg.norm(K3,2)+Umax/2)
    r,a=alpha_bound(beta3,Umax,D)
    assert 0<a<1 and 6*r*r<1
    s3=rng.integers(0,2,size=N3,dtype=int)
    dx=odds(K3,U3,v3,s3,0,beta3); dy=odds(K3,U3,v3,s3,1,beta3)
    assert np.isfinite(dx+dy)
    # Numeric single-site influences compared with the individual resolvent bounds.
    maxratio=0.; maxinfl=0.
    for x in range(N3):
        for y in range(N3):
            if x==y: continue
            c1=list(coords[x]); c2=list(coords[y]); d=sum(min(abs(c1[j]-c2[j]),3-abs(c1[j]-c2[j])) for j in range(3))
            sb=s3.copy(); sb[y]=0; a0=odds(K3,U3,v3,sb,x,beta3)
            sb[y]=1; a1=odds(K3,U3,v3,sb,x,beta3)
            p=lambda x: 1/(1+np.exp(-x))
            influence=abs(p(a0)-p(a1))
            bound=(beta3*Umax)**2/(16*(1-r)**2)*r**(2*d)
            maxratio=max(maxratio, influence/bound)
            maxinfl=max(maxinfl, influence)
            assert influence <= bound+5e-12,(x,y,d,influence,bound)
    # Empirical validation in the three-site static model via heatbath chains.
    s=np.zeros(n,dtype=int)
    visit=np.zeros(1<<n,dtype=int)
    for j in range(60000):
        x=rng.integers(0,n)
        val=odds(K,U,v,s,x,beta)
        s[x]=int(rng.random()<1/(1+np.exp(-val)))
        if j>=10000 and (j%7)==0:
            idx=sum(int(s[i])<<i for i in range(n))
            visit[idx]+=1
    pemp=visit/visit.sum()
    pexact=np.zeros(1<<n)
    for st,p in zip(states,probs):
        idx=sum(int(st[i])<<i for i in range(n)); pexact[idx]=p
    tv=float(np.abs(pemp-pexact).sum()/2)
    assert tv<.05,tv
    pstar=1/(1+np.exp(beta3*(np.max(np.abs(v3))+Umax/2)))
    out={
        'model':'3D periodic Falicov-Kimball: static down species, mobile up species',
        'date':'2026-11-22 KST',
        'small_ring':{'N':n,'beta':beta,'Z_CAR':zfock,'Z_static_positive':zstatic,
                      'relative_diff':abs(zfock-zstatic)/zfock,
                      'telescoping_relative_diff':abs(zpartial[0]*telesc-zfock)/zfock,
                      'max_conditional_tv_influence':cmax,
                      'max_conditional_logit_change':bmax,
                      'matsubara_density_response':mats,
                      'central_difference_density_response':fd,
                      'matsubara_abs_error':abs(fd-mats),
                      'heatbath_empirical_TV':tv,'heatbath_observations':int(visit.sum())},
        'torus':{'shape':[3,3,3],'N':N3,'beta':beta3,'t':t3,'Umax':Umax,
                 'twist':[-1,1,-1], 'flux':[.43,-.32,.21],
                 'norm_K':float(np.linalg.norm(K3,2)),'D':D,'r':r,
                 'six_r2':6*r*r,'alpha_Dobrushin_bound':a,
                 'pstar':pstar,'max_sampled_conditional_TV_influence':maxinfl,
                 'max_ratio_influence_to_bound':maxratio,
                 'logit_sample_x0':dx},
        'judgment':'CLOSED for specified high-temperature grand-canonical static-down family; both-spin mobile not claimed'
    }
    path=Path(__file__).resolve().parent.parent/'results'/'falicov_dobrushin_20261122.json'
    path.write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    print(json.dumps(out,indent=2,ensure_ascii=False))

if __name__=='__main__':
    verify()
