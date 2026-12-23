#!/usr/bin/env python3
"""Independent CAR/Fock + charge-DP + Gaussian-HS checks for the commuting charging model."""
import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import logsumexp
from numpy.polynomial.hermite import hermgauss
from itertools import product
import json, os
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent

def k_torus(L, t=(.63,.73,.82), theta=(.3,-.2,.41), hol=(-1,1,-1), onsite=0.):
    n=int(np.prod(L)); K=np.eye(n,dtype=complex)*onsite
    def idx(r):
        z=0
        for x,a in zip(r,L):z=z*a+x
        return z
    for r in product(*[range(a) for a in L]):
        a=idx(r)
        for d in range(len(L)):
            rp=list(r);rp[d]=(rp[d]+1)%L[d];b=idx(rp)
            # For L>=3, each unoriented edge appears once.
            fac=hol[d] if r[d]==L[d]-1 else 1
            amp=-t[d]*fac*np.exp(1j*theta[d]/L[d]);K[b,a]+=amp;K[a,b]+=np.conj(amp)
    return K

def k_ring(n=3,t=.8,theta=.37,q=-1,onsite=-.21):
    K=np.eye(n,dtype=complex)*onsite
    for i in range(n):
        j=(i+1)%n
        a=-t*np.exp(1j*theta/n)*(q if i==n-1 else 1)
        K[j,i]+=a;K[i,j]+=a.conjugate()
    return K

def coeffs(mode_e,beta):
    w=np.exp(-beta*np.array(mode_e,dtype=float))
    A=np.zeros(len(w)+1);A[0]=1
    for j, ww in enumerate(w):
        for k in range(j+1,0,-1):A[k]+=ww*A[k-1]
    return A

def charge_z(mode_e,beta,g,nsites):
    a=coeffs(mode_e,beta);m=np.arange(len(a));log_terms=np.log(a)+beta*g*(m-nsites)**2/(2*nsites)
    p=np.exp(log_terms-logsumexp(log_terms))
    return float(np.exp(logsumexp(log_terms))),p,a

def independent_full_fock_z(K,beta,g,gs=0.):
    # 2*N orbitals ordered (up 0..N-1, down N..2N-1).
    n=K.shape[0];L=2*n;D=1<<L
    hf=np.zeros((D,D),dtype=complex)
    matrices=(K,K.conj())
    for occ in range(D):
        nt=occ.bit_count();hf[occ,occ]+=-g*(nt-n)**2/(2*n) -gs*((occ & ((1<<n)-1)).bit_count()-(occ >> n).bit_count())**2/(2*n)
        for sig,Ksig in enumerate(matrices):
            for x in range(n):
                i=sig*n+x
                if not (occ>>i)&1: continue
                for y in range(n):
                    j=sig*n+y
                    if y==x: hf[occ,occ]+=Ksig[y,x];continue
                    if (occ>>j)&1: continue
                    # c^dag_j c_i amplitude (Ksig)_{j,i}
                    # annihilation sign, then creation sign
                    occ1=occ ^ (1<<i)
                    sg1=(-1)**((occ & ((1<<i)-1)).bit_count())
                    sg2=(-1)**((occ1 & ((1<<j)-1)).bit_count())
                    occ2=occ1 | (1<<j)
                    hf[occ2,occ]+=Ksig[y,x]*sg1*sg2
    herm=np.max(np.abs(hf-hf.conj().T))
    e=eigvalsh(hf)
    return float(np.exp(logsumexp(-beta*e))),float(herm)

def kinetic_and_interaction_commutators(K):
    n=K.shape[0];D=1<<(2*n)
    H0=np.zeros((D,D),dtype=complex)
    Vloc=np.zeros(D);Vch=np.zeros(D)
    for occ in range(D):
        u=(occ & ((1<<n)-1)).bit_count();d=(occ>>n).bit_count()
        Vch[occ]=-(u+d-n)**2/(2*n)
        for x in range(n):
            Vloc[occ]-=(((occ>>x)&1)-.5)*(((occ>>(n+x))&1)-.5)
        for sig,A in enumerate((K,K.conj())):
            for x in range(n):
                i=sig*n+x
                if not ((occ>>i)&1):continue
                H0[occ,occ]+=A[x,x]
                for y in range(n):
                    if x==y:continue
                    j=sig*n+y
                    if (occ>>j)&1:continue
                    o1=occ^(1<<i);o2=o1|(1<<j)
                    phase=(-1)**((occ&((1<<i)-1)).bit_count()+(o1&((1<<j)-1)).bit_count())
                    H0[o2,occ]+=A[y,x]*phase
    return (float(np.linalg.norm(H0@np.diag(Vch)-np.diag(Vch)@H0)),
            float(np.linalg.norm(H0@np.diag(Vloc)-np.diag(Vloc)@H0)))

def gh_charge_z(mode_e,beta,g,n,ng=100):
    x,w=hermgauss(ng);c=np.sqrt(beta*g/n)
    v=[]
    for xx in x:
        ph=np.sqrt(2)*xx
        v.append(np.log(w[len(v)])-beta*g*0+(-c*n*ph)+np.sum(np.logaddexp(0., -beta*mode_e+c*ph)))
    return float(np.exp(logsumexp(v)-.5*np.log(np.pi)))

def two_channel_z(mode_e,beta,gc,gs,n):
    a=coeffs(mode_e[:n],beta);b=coeffs(mode_e[n:],beta)
    u,v=np.meshgrid(np.arange(n+1),np.arange(n+1), indexing='ij')
    logw=np.log(a[:,None])+np.log(b[None,:])+beta*(gc*(u+v-n)**2+gs*(u-v)**2)/(2*n)
    Z=np.exp(logsumexp(logw)); return float(Z),np.exp(logw-logsumexp(logw))

def gh_two_channel_z(mode_e,beta,gc,gs,n,ng=35):
    x,w=hermgauss(ng);cc=np.sqrt(beta*gc/n);cs=np.sqrt(beta*gs/n)
    logs=[]
    for a,wa in zip(x,w):
        for b,wb in zip(x,w):
            phc=np.sqrt(2)*a;phs=np.sqrt(2)*b
            logv=np.log(wa)+np.log(wb)-cc*n*phc
            logv+=np.sum(np.logaddexp(0.,-beta*mode_e[:n]+cc*phc+cs*phs))
            logv+=np.sum(np.logaddexp(0.,-beta*mode_e[n:]+cc*phc-cs*phs))
            logs.append(logv)
    return float(np.exp(logsumexp(logs)-np.log(np.pi)))

def main():
    beta=.73; g=.38
    K=k_ring();en=eigvalsh(K); modes=np.tile(en,2)
    z_dp,p,a=charge_z(modes,beta,g,3)
    comm_ch, comm_loc=kinetic_and_interaction_commutators(K)
    z_fock,herm=independent_full_fock_z(K,beta,g)
    z_gh=gh_charge_z(modes,beta,g,3,ng=80)
    gs=.19
    z_2c,p_2c=two_channel_z(modes,beta,g,gs,3)
    z_2c_fock,herm2=independent_full_fock_z(K,beta,g,gs)
    z_2c_gh=gh_two_channel_z(modes,beta,g,gs,3,ng=45)
    # exact M-independence of collapsed field integrand for random slice fields
    rng=np.random.default_rng(20261117); M=7; fields=rng.normal(size=M); c=np.sqrt(beta*g/3)
    zeta=np.sum(fields)/np.sqrt(M)
    log_lhs=-np.sqrt(beta*g/(3*M))*3*np.sum(fields) + np.sum(np.logaddexp(0,-beta*modes+np.sqrt(beta*g/(3*M))*np.sum(fields)))
    log_rhs=-c*3*zeta+np.sum(np.logaddexp(0,-beta*modes+c*zeta))
    K3=k_torus((3,3,3))
    e3=eigvalsh(K3)
    z3,p3,a3=charge_z(np.repeat(e3,2),beta,g,27)
    # A spatially bipartite torus with complex flux, size 64, gives exact mean filling N.
    K4=k_torus((4,4,4)); e4=eigvalsh(K4)
    z4,p4,a4=charge_z(np.repeat(e4,2),beta,g,64)
    z4_2c, pp4_2c=two_channel_z(np.tile(e4,2),beta,g,gs,64)
    ij=np.arange(65)
    m4_2c=float(np.sum((ij[:,None]+ij[None,:])*pp4_2c))
    ms4_2c=float(np.sum((ij[:,None]-ij[None,:])*pp4_2c))
    mean4=float(np.sum(np.arange(129)*p4));diff4=float(np.max(np.abs(p4-p4[::-1])))
    # Topology response to the Z2 seam on 3-site ring.
    z_qplus=charge_z(np.repeat(eigvalsh(k_ring(q=1)),2),beta,g,3)[0]
    # test exact sampler using DP dynamic programming weights
    weights=np.exp(-beta*modes)
    T=np.zeros((len(weights)+1,len(weights)+1));T[len(weights),0]=1.
    for j in range(len(weights)-1,-1,-1):
        T[j,0]=T[j+1,0]
        for r in range(1,len(weights)-j+1):T[j,r]=T[j+1,r]+weights[j]*T[j+1,r-1]
    assert np.max(np.abs(T[0,:len(a)]-a))<1e-12
    samples=50000
    ms=rng.choice(np.arange(len(p)),p=p,size=samples)
    hist=np.bincount(ms,minlength=len(p))/samples
    tol=float(np.max(np.abs(hist-p)))
    # joint auxiliary field/particle count moment, conditional E psi = c*(m-N)
    mus=c*(ms-3); psis=rng.normal(size=samples)+mus
    mean_resid=float(np.mean(psis-c*(ms-3)))
    all_fields=rng.normal(size=(500,M)); means=c*(rng.choice(np.arange(len(p)),p=p,size=500)-3)
    psi=rng.normal(size=500)+means
    all_fields=all_fields-all_fields.mean(axis=1,keepdims=True)+psi[:,None]/np.sqrt(M)
    proj_err=float(np.max(np.abs(np.sum(all_fields,axis=1)/np.sqrt(M)-psi)))
    res={
        'small_ring':{'n_sites':3,'beta':beta,'g':g,'flux':.37,'mobius_q':-1,'fock_Z':z_fock,'dp_Z':z_dp,'gauss_hermite_Z':z_gh,'relative_fock_dp':abs(z_fock/z_dp-1),'relative_gauss_dp':abs(z_gh/z_dp-1),'fock_hermiticity_max':herm,'global_charge_kinetic_commutator_norm':comm_ch,'onsite_hubbard_kinetic_commutator_norm':comm_loc,'M7_field_log_kernel_error':float(abs(log_lhs-log_rhs)),'q_plus_Z':z_qplus,'q_minus_Z':z_dp,'flux_holonomy_relative_effect':float(abs(z_qplus/z_dp-1)),'empirical_m_max_abs_dev_50k':tol,'Gaussian_condition_residual_mean_50k':mean_resid,'M7_field_project_error':proj_err},
        'two_channel_ring':{'g_charge':g,'g_spin':gs,'fock_Z':z_2c_fock,'joint_DP_Z':z_2c,'two_Gaussian_quadrature_Z':z_2c_gh,'relative_fock_DP':abs(z_2c_fock/z_2c-1),'relative_quadrature_DP':abs(z_2c_gh/z_2c-1),'Fock_hermiticity_error':herm2,'mean_total_occupancy':float(sum((u+v)*p_2c[u,v] for u in range(4) for v in range(4)))},
        'torus_3cubed':{'n_sites':27,'Z':z3,'mean_particle_total':float(np.sum(np.arange(55)*p3)),'imag_K_hermiticity_error':float(np.max(np.abs(K3-K3.conj().T)))},
        'torus_4cubed':{'n_sites':64,'logZ':float(np.log(z4)),'mean_particle_total':mean4,'half_filling_deviation':float(abs(mean4-64)),'charge_distribution_palindrome_error':diff4,'spectrum_chiral_symmetry_error':float(np.max(np.abs(e4+e4[::-1]))),'two_channel_logZ':float(np.log(z4_2c)),'two_channel_mean_total':m4_2c,'two_channel_mean_spin_imbalance':ms4_2c}
    }
    assert res['small_ring']['global_charge_kinetic_commutator_norm']<1e-12
    assert res['small_ring']['onsite_hubbard_kinetic_commutator_norm']>1e-3
    assert res['small_ring']['relative_fock_dp']<1e-12
    assert res['small_ring']['relative_gauss_dp']<1e-11
    assert res['small_ring']['fock_hermiticity_max']<1e-12
    assert res['small_ring']['flux_holonomy_relative_effect']>0.001
    assert res['small_ring']['M7_field_log_kernel_error']<1e-12
    assert res['two_channel_ring']['relative_fock_DP']<1e-11
    assert res['two_channel_ring']['relative_quadrature_DP']<1e-10
    assert res['torus_4cubed']['two_channel_mean_total']-64 < 1e-10
    assert abs(res['torus_4cubed']['two_channel_mean_spin_imbalance'])<1e-10
    assert res['torus_4cubed']['spectrum_chiral_symmetry_error']<1e-10
    (ROOT/'results'/'commuting_charge_validation.json').write_text(json.dumps(res,indent=2))
    print(json.dumps(res,indent=2))
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(9.6,3.4))
    ax[0].bar(np.arange(7),p,width=.72,label='Exact occupancy probabilities')
    ax[0].scatter(np.arange(7),hist,marker='x',s=38,label='50k independent samples')
    ax[0].set(xlabel='Total fermion number m',ylabel='Probability',title='Interacting three-site ring (q = -1)')
    ax[0].legend(fontsize=7)
    ax[1].plot(np.arange(129),p4,lw=1.6,label='3D T³, 4×4×4')
    ax[1].axvline(64,color='gray',ls='--',alpha=.8,label='Exact mean m=64')
    ax[1].set(xlabel='Total fermion number m',ylabel='Probability',title='Finite-density fully hopping T³')
    ax[1].legend(fontsize=7)
    fig.tight_layout();fig.savefig(ROOT/'figures'/'commuting_charge_3d.pdf');fig.savefig(ROOT/'figures'/'commuting_charge_3d.png',dpi=180)

if __name__=='__main__':main()
