"""R20 diagnostics. Integer resultant is exact; eigenbasis tests are floating point.
No claim of exact gap grouping from numerical tolerances, or of an infinite-size fit.
"""
import json, math, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import eigh, schur
from scipy.sparse.linalg import expm_multiply
from scipy.sparse import csr_matrix, kron, eye
import sympy as sp

ROOT=Path(__file__).resolve().parent.parent
TOL=2e-8
GAMMA=.19
J,g,h=.6,1.,.4
j=2*J+g+h

def matrices(N):
    d=2**N; H=np.zeros((d,d)); shift=np.zeros((d,d)); fs=[]
    z=np.array([[1-2*((a>>i)&1) for a in range(d)] for i in range(N)])
    H[np.diag_indices(d)]=-J*np.sum(z*np.roll(z,-1,axis=0),axis=0)-h*z.sum(axis=0)
    for i in range(N):
        X=np.zeros((d,d)); X[np.arange(d)^(1<<i),np.arange(d)]=1
        H-=g*X; fs.extend([X,np.diag(z[i])])
    for a in range(d): shift[((a<<1)&(d-1))|(a>>(N-1)),a]=1
    return H,shift,fs

def groups(vals,tol=TOL):
    order=np.argsort(vals); cuts=np.where(np.diff(vals[order])>tol)[0]+1
    return np.split(order,cuts)

def symbasis(H,T,N):
    E,V=eigh(H); k=np.zeros(len(E),dtype=int)
    for group in groups(E):
        U=V[:,group]; t=U.conj().T@T@U
        tri, W=schur(t,output='complex'); V=V.astype(complex)
        V[:,group]=U@W; k[group]=np.rint(np.angle(np.diag(tri))*N/(2*np.pi)).astype(int)%N
    err=float(np.linalg.norm(H@V-V*E)); terr=float(np.linalg.norm(T@V-V*np.exp(2j*np.pi*k/N)))
    assert err<1e-6 and terr<1e-6
    return E,V,k,err,terr

def exact_resultant():
    N=4; d=16; y,x=sp.symbols('y x'); H=sp.zeros(d)
    for a in range(d):
        z=[1-2*((a>>i)&1) for i in range(N)]
        H[a,a]=-sum(3*z[i]*z[(i+1)%N]+2*z[i] for i in range(N))
        for i in range(N): H[a^(1<<i),a]=-5
    p=H.charpoly(y).as_expr(); R=sp.Poly(sp.resultant(p,p.subs(y,y+x),y),x)
    hist={int(m):int(f.degree()) for f,m in R.sqf_list()[1]}
    assert R.degree()==d*d and hist=={1:72,2:36,3:18,4:2,12:2,26:1}
    assert min(k[0] for k,v in R.terms())==26
    return {'scaled_H':'5 H_4, J=3,g=5,h=2','characteristic_polynomial':str(sp.factor(p)), 'gap_resultant_degree':int(R.degree()),'exact_nonzero_signed_gap_histogram':{str(k):v for k,v in hist.items() if k!=26},'zero_gap_multiplicity':26}

def run(N):
    H,T,fs=matrices(N); E,V,mom,err,terr=symbasis(H,T,N); d=len(E); W=E[-1]-E[0]
    F=[V.conj().T@f@V for f in fs]; A=F[1];
    diff=E[:,None]-E[None,:]; gidx=groups(diff.ravel()); mult=[len(z) for z in gidx if abs(diff.ravel()[z[0]])>TOL]
    e_groups=groups(E); dm=max(len(set(mom[z])) for z in e_groups)
    out={'N':N,'energy_eigenbasis_residual':err,'translation_eigenbasis_residual':terr,
         'numerical_max_nonzero_gap_multiplicity':int(max(mult)), 'numerical_unique_signed_gaps':int(sum(z==1 for z in mult)),
         'numerical_max_distinct_momenta_per_energy':int(dm),'temperatures':[]}
    for beta in [.04,.4,1.]:
        p=np.exp(-beta*(E-E[0])); p/=p.sum(); sqrtp=np.sqrt(p)
        weights=sqrtp[:,None]*sqrtp[None,:]
        KG=lambda B:float(np.sum(weights*np.abs(B)**2))
        GG=lambda B:float(np.sum(p[None,:]*np.abs(B)**2))
        avg=lambda B:float(np.real(np.dot(p,np.diag(B))))
        center=A-avg(A)*np.eye(d)
        transfers=(mom[:,None]-mom[None,:])%N
        modes=[center*(transfers==r) for r in range(N)]
        B=modes[0]; m2=GG(B); m2K=KG(B); diagvar=float(np.sum(p*np.abs(np.diag(center))**2))
        C=diff*B; D=B@C-C@B; fsu=avg(D)
        assert diagvar<=m2+1e-9 and m2-m2K<=beta*fsu/8+1e-9
        q=1; a=1.; d0=8*j*q*q*a*a
        assert np.linalg.norm(D,2)<=d0/N+1e-8
        # Exact finite-volume comparison R_N = exp(beta W)/4, not the imported uniform constant.
        R=math.exp(beta*W)/4; Cmod=math.exp(beta*W/4); Mq=(1+Cmod)**2
        v=q*q*a*a*(8*R+beta*j); U=32*R*Mq*Mq*q*q*a*a*v; b=beta*d0/4
        M4=(b+math.sqrt(b*b+4*(v*v+U+b*v)))/2
        assert m2<=v/N+1e-8
        m4max=0.; fourier_bound_sum=0.
        for Ar in modes:
            Rr=(Ar+Ar.conj().T)/2; Ir=(Ar-Ar.conj().T)/(2*j_complex)
            r2=Rr@Rr; i2=Ir@Ir
            m4r,m4i=GG(r2),GG(i2); m4max=max(m4max,m4r,m4i)
            assert max(m4r,m4i)<=(M4/N)**2+1e-8
            fourier_bound_sum+=8*(m4r+m4i)
        Wzero=GG(center*(np.abs(diff)<TOL)); zero_fourth_bound=math.sqrt(dm*fourier_bound_sum)
        assert Wzero<=zero_fourth_bound+1e-8
        # Extreme gap endpoints are nondegenerate analytically (Perron-Frobenius).
        rates=np.exp(-beta*diff/2)*GAMMA
        losses=np.zeros(d); diagonal_differences=0.
        for f in F:
            L=rates*np.abs(f)**2; losses+=L.sum(axis=0)-np.diag(L)
            diagonal_differences+=GAMMA*abs(f[-1,-1]-f[0,0])**2/2
        lam=(losses[0]+losses[-1])/2+diagonal_differences
        low=GAMMA*N*math.exp(-math.sqrt(2)*beta*j)
        assert lam>=low-1e-9
        # Exact block formula in GNS/KMS; a single largest-frequency matrix unit.
        B0=np.zeros((d,d),complex); B0[-1,0]=1
        mu=E[-1]-E[0]; kms=0.; direct=0.; pauli0=0.
        for f in F:
            c=f@B0-B0@f
            kms+=KG(c); direct+=float(np.sum(p[None,:]*np.exp(-beta*(diff-mu)/2)*np.abs(c)**2))*GAMMA/2
            C0=(p[:,None]*p[None,:])**.25*B0
            pauli0+=float(np.linalg.norm(f@C0-C0@f)**2)
        exact=GAMMA/2*math.exp(beta*mu/2)*kms
        assert abs(direct-exact)<1e-7 and abs(direct/GG(B0)-lam)<1e-7
        # Test rank lower bound, including exact dimension 1 for the extreme gap.
        cutoff=max(1,N//8); Q=sum(math.comb(2*N,u) for u in range(cutoff)); theta=min(1.,Q/d)
        C0=(p[:,None]*p[None,:])**.25*B0
        assert pauli0+1e-12>=4*cutoff*(1-theta)*float(np.linalg.norm(C0)**2)
        ranklow=None
        if beta*j/2<1:
            delta=(beta*j/2)/(1-beta*j/2)
            ranklow=2*GAMMA*max(0.,math.sqrt(cutoff*(1-theta))-delta*math.sqrt(2*N))**2
            assert lam+1e-9>=ranklow
        direct_time_res=None
        if N==4 and beta==.4:
            # Independent, explicitly assembled secular GKSL matrix (column vec).
            Id=eye(d,format='csr',dtype=complex)
            superop=csr_matrix(np.diag((1j*diff).ravel(order='F')))
            for f in F:
                for ids in gidx:
                    freq=float(diff.ravel()[ids[0]])
                    m,n=np.unravel_index(ids,(d,d))
                    L=csr_matrix((f[m,n],(m,n)),shape=(d,d))
                    loss=L.conj().T@L
                    superop+=GAMMA*math.exp(-beta*freq/2)*(kron(L.T,L.conj().T,format='csr')-.5*kron(Id,loss,format='csr')-.5*kron(loss.T,Id,format='csr'))
            Bvec=B0.ravel(order='F')
            vals=expm_multiply(superop,Bvec,start=0.,stop=.8,num=5)
            times=np.linspace(0,.8,5)
            direct_time_res=float(max(np.linalg.norm(y-np.exp((-lam+1j*mu)*t)*Bvec) for t,y in zip(times,vals)))
            assert direct_time_res<1e-8
        out['temperatures'].append({'beta':beta,'diag_gibbs_variance':diagvar,'spatial_GNS_variance':m2,'spatial_KMS_variance':m2K,
             'f_sum':fsu,'f_sum_slack':beta*fsu/8-(m2-m2K),'max_fourier_fourth_moment':m4max,
             'zero_frequency_GNS_weight':Wzero,'data_dependent_fourth_moment_bound':zero_fourth_bound,
             'extreme_coherence_decay':lam,'extreme_coherence_analytic_lower_bound':low,'rank_lower_bound':ranklow,
             'direct_GKSL_time_residual':direct_time_res,'weighted_form_residual':abs(direct-exact),'coherence_rate_residual':abs(direct/GG(B0)-lam)})
    return out

# 2i, not twice the energy norm j.
j_complex=1j
if __name__=='__main__':
    result={'status':'PASS','environment':{'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sp.__version__},'parameters':{'J':J,'g':g,'h':h,'local_strength':j,'gamma0':GAMMA},'exact':exact_resultant(),'finite_size':[run(N) for N in [4,6,8]],'scope':'Numerical Bohr grouping is diagnostic only; the N=4 integer difference resultant is exact. No asymptotic rank or strong ETH claim.'}
    (ROOT/'results').mkdir(exist_ok=True)
    (ROOT/'results'/'verification_r20.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
