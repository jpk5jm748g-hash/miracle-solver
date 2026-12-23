#!/usr/bin/env python3
"""Independent finite-Fock and static-sector audit of sign-free FK Hubbard.
Standard NumPy/SciPy code, deterministic seed 20261121.
"""
import itertools, json, math, pathlib
import numpy as np
from scipy.linalg import expm
from numpy.polynomial.hermite import hermgauss

HERE=pathlib.Path(__file__).resolve().parent.parent
OUT=HERE/'results'/'verify_static_down_20261121.json'

def masks(n,p):
    return [sum(1<<x for x in xs) for xs in itertools.combinations(range(n),p)]

def dgamma(k,p):
    n=len(k); bas=masks(n,p); idx={m:i for i,m in enumerate(bas)}
    mat=np.zeros((len(bas),len(bas)),complex)
    for col,m in enumerate(bas):
        for j in range(n):
            if not(m>>j&1): continue
            sign_j=(-1)**((m & ((1<<j)-1)).bit_count())
            m1=m^(1<<j)
            for i in range(n):
                if m1>>i&1: continue
                sign_i=(-1)**((m1 & ((1<<i)-1)).bit_count())
                m2=m1|(1<<i)
                mat[idx[m2],col]+=sign_i*sign_j*k[i,j]
    assert np.linalg.norm(mat-mat.conj().T)<1e-12
    return mat,bas

def ep(vals,p):
    # Elementary symmetric coefficients; no unexpanded minors or determinants.
    out=np.zeros(p+1,dtype=complex);out[0]=1
    for j,v in enumerate(vals):
        for k in range(min(j+1,p),0,-1): out[k]+=v*out[k-1]
    return out[p]

def make_ring(n=4):
    K=np.diag([0.10,-0.04,0.07,-0.08][:n]).astype(complex)
    theta=.57; seam=-1
    for x in range(n):
        y=(x+1)%n
        phase=np.exp(1j*theta/n)*(seam if x==n-1 else 1)
        z=-.65*phase
        K[y,x]+=z; K[x,y]+=np.conj(z)
    return K

def make_torus(dims=(3,3,3)):
    n=int(np.prod(dims)); K=np.zeros((n,n),complex)
    strengths=(.31,.38,.29); angles=(.23,-.41,.37); seam=(-1,1,-1)
    def ix(c):return np.ravel_multi_index(c,dims)
    for c in itertools.product(*(range(d) for d in dims)):
        a=ix(c)
        for axis in range(3):
            nxt=list(c);nxt[axis]=(c[axis]+1)%dims[axis]
            b=ix(tuple(nxt))
            phase=np.exp(1j*angles[axis]/dims[axis])
            if c[axis]==dims[axis]-1: phase*=seam[axis]
            z=-strengths[axis]*phase
            K[b,a]+=z;K[a,b]+=np.conj(z)
    K+=np.diag(np.array([0.025*np.cos(.37*j) for j in range(n)]))
    assert np.linalg.norm(K-K.conj().T)<1e-12
    return K

def finite_sector_full_fock(K,U,v,beta,p,q):
    n=len(U);hu,upm=dgamma(K,p);down=masks(n,q)
    nu,nq=len(upm),len(down)
    H=np.kron(np.eye(nq),hu)
    for jd,ms in enumerate(down):
        s=np.array([(ms>>x)&1 for x in range(n)])
        for ju,mu in enumerate(upm):
            occ=np.array([(mu>>x)&1 for x in range(n)])
            V=float(np.dot(v,s)+np.dot(U,(occ-.5)*(s-.5)))
            H[jd*nu+ju,jd*nu+ju]+=V
    assert np.linalg.norm(H-H.conj().T)<1e-11
    zFock=float(np.exp(-beta*np.linalg.eigvalsh(H)).sum())
    zsplit={}
    KT=np.kron(np.eye(nq),hu)
    VD=np.real(np.diag(H-KT))
    for M in (1,2,3,6):
        tau=beta/M
        TM=expm(-tau*KT)@np.diag(np.exp(-tau*VD))
        zsplit[M]=float(np.trace(np.linalg.matrix_power(TM,M)).real)
    return zFock,zsplit,down

def positive_sector_sum(K,U,v,beta,p,q,M=None):
    n=len(U); E=expm(-beta*K/M) if M is not None else None
    vals=[]; subsets=[]
    for xs in itertools.combinations(range(n),q):
        s=np.zeros(n);s[list(xs)]=1
        d=U*(s-.5)
        c=float(np.dot(v,s)-.5*d.sum())
        if M is None:
            single=np.linalg.eigvalsh(K+np.diag(d))
            es=ep(np.exp(-beta*single),p).real
        else:
            B=E@np.diag(np.exp(-beta*d/M))
            ev=np.linalg.eigvals(B)
            assert max(abs(ev.imag))<1e-9
            assert min(ev.real)>0
            es=ep(ev**M,p).real
        w=float(np.exp(-beta*c)*es)
        assert w>0
        vals.append(w);subsets.append(xs)
    return float(math.fsum(vals)),np.array(vals),subsets

def main():
    beta=.72; K=make_ring(); U=np.array([.64,.37,.83,.59]);v=np.array([.08,-.12,.04,.01]);n=4
    sectors=[]
    for p,q in [(1,2),(2,2),(2,3),(3,1)]:
        fock,split,_=finite_sector_full_fock(K,U,v,beta,p,q)
        exact,weights,sets=positive_sector_sum(K,U,v,beta,p,q)
        err=abs(fock-exact)/fock
        te={}
        for m,z in split.items():
            zs,ws,_=positive_sector_sum(K,U,v,beta,p,q,m)
            te[str(m)]=dict(fock_split=z,positive_sum=zs,rel_error=abs(z-zs)/z)
        sectors.append(dict(p=p,q=q,full_fock=fock,static_positive=exact,relative_error=err,
            minimum_weight=float(weights.min()),trotter=te))
        assert err<3e-13
        assert max(x['rel_error'] for x in te.values())<5e-13
    # Independent Gaussian HS scalar check at all four local occupation sectors.
    nodes,gweights=hermgauss(18)
    hsmax=0.
    for nu in (0,1):
      for nd in (0,1):
        t=.71
        lhs=np.exp(-t*.82*(nu-.5)*(nd-.5))
        rhs=np.exp(-t*.82/4)*sum(gweights/np.sqrt(np.pi)*np.exp(np.sqrt(2*t*.82)*nodes*(nu-nd)))
        hsmax=max(hsmax,abs(lhs-rhs))
    # 3D spatial extent and local U(1) covariance with nontrivial Z2 seams.
    KT=make_torus(); n3=len(KT);U3=np.array([.33+.11*(j%4) for j in range(n3)]);v3=np.array([.01*np.sin(j) for j in range(n3)])
    p3=13;q3=2;b3=.55
    z3,wei,sets=positive_sector_sum(KT,U3,v3,b3,p3,q3)
    rng=np.random.default_rng(20261121)
    phases=np.exp(1j*rng.uniform(-np.pi,np.pi,n3))
    G=np.diag(phases)
    Kprime=G@KT@G.conj().T
    z3prime,w2,_=positive_sector_sum(Kprime,U3,v3,b3,p3,q3)
    gauge=float(abs(z3-z3prime)/z3)
    # Independent exact multinomial sampler: frequencies for static occupations.
    probs=wei/wei.sum(); shots=30000
    sample=rng.choice(len(sets),size=shots,p=probs)
    empirical=np.bincount(sample,minlength=len(sets))/shots
    tv=.5*np.abs(empirical-probs).sum()
    occ1_exact=sum(prob*(1 in xs) for xs,prob in zip(sets,probs))
    occ1_emp=float(np.mean([1 in sets[s] for s in sample]))
    stderr=float(np.sqrt(occ1_exact*(1-occ1_exact)/shots))
    assert abs(occ1_emp-occ1_exact)<5*stderr
    # Check 3D noncommutation on an actual finite Fock one-particle sector.
    s=np.zeros(n3);s[list(sets[3])]=1
    D=np.diag(U3*(s-.5)); comm=float(np.linalg.norm(KT@D-D@KT))
    assert comm>1e-6
    out=dict(date='2026-11-21 KST',method='Fock CAR versus exact static-sector spectral sum',
      parameters_4_site=dict(beta=beta,U=U.tolist(),v=v.tolist(),flux_theta=.57,seam=-1),
      sectors=sectors,max_exact_relative_error=max(x['relative_error'] for x in sectors),
      max_trotter_relative_error=max(x['rel_error'] for y in sectors for x in y['trotter'].values()),
      gaussian_hs_atom_error=float(hsmax),
      torus=dict(dims=[3,3,3],N=n3,p=p3,q=q3,number_down_configs=len(sets),Z=z3,minimum_static_weight=float(wei.min()),
         gauge_relative_error=gauge,empirical_TV=tv,shots=shots,occupation_x1_exact=occ1_exact,
         occupation_x1_empirical=occ1_emp,occupation_standard_error=stderr,
         noncommuting_kinetic_potential_norm=comm))
    OUT.parent.mkdir(parents=True,exist_ok=True);OUT.write_text(json.dumps(out,indent=2,ensure_ascii=False))
    print('Static-down exact proof verification')
    for i in sectors:
        print('p,q=',i['p'],i['q'],'Fock',format(i['full_fock'],'.12f'),'sector',format(i['static_positive'],'.12f'),'rel',i['relative_error'])
    print('max full rel',out['max_exact_relative_error'],'split rel',out['max_trotter_relative_error'],'HS',hsmax)
    print('3D Z',z3,'minW',wei.min(),'gauge rel',gauge,'comm norm',comm,'TV',tv)
    print('results at',OUT)

if __name__=='__main__':main()
