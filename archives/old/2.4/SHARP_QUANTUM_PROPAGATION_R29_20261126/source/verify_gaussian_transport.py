#!/usr/bin/env python3
"""R02 verification: Haken--Strobl renewal, exact variance, twist and phase code.

All tests have independent finite-matrix and analytic sides. Floating point
residuals are diagnostic checks, not interval-arithmetic proof certificates.

python source/verify_gaussian_transport.py
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose
from scipy.sparse import csr_matrix, eye, diags, kron
from scipy.sparse.linalg import spsolve, expm_multiply
from scipy.special import jv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
FIG=ROOT/'figures';RES=ROOT/'results'
FIG.mkdir(exist_ok=True);RES.mkdir(exist_ok=True)
GAMMA=0.7; J=1.0

def cyclic_h(N,J):
    h=np.zeros((N,N),complex)
    for x in range(N):
        h[x,(x+1)%N]+=J
        h[x,(x-1)%N]+=J
    return csr_matrix(h)

def one_particle_liouville(h,gamma):
    N=h.shape[0]; I=eye(N,format='csr',dtype=complex)
    diag=np.ones(N*N);diag[np.arange(N)*(N+1)]=0
    return -1j*(kron(h,I,format='csr')-kron(I,h.T,format='csr'))-diags(gamma*diag,format='csr')

def exact_var(t,J,gamma):
    t=np.asarray(t,float)
    if gamma==0:
        return 2*J**2*t**2
    # Stable at small gamma*t, including cancellation in 1-exp(-z).
    z=gamma*t
    return (4*J**2/gamma**2)*(z+np.expm1(-z))

def laplace_cycle(q,s,N,J,gamma):
    k=2*np.pi*np.arange(N)/N
    e=lambda v:2*J*np.cos(v)
    A=np.mean(1/(s+gamma+1j*(e(k+q)-e(k))))
    return A/(1-gamma*A)

def finite_resolvent(N,J,gamma,q,s):
    h=cyclic_h(N,J); L=one_particle_liouville(h,gamma)
    x=np.zeros(N*N,complex);x[0]=1.
    r=spsolve(s*eye(N*N,format='csr')-L,x).reshape((N,N))
    return np.sum(np.exp(1j*q*np.arange(N))*np.diag(r))

def full_liouville(h,gamma,kappa):
    N=h.shape[0]; dim=N+1
    H=csr_matrix((dim,dim),dtype=complex).tolil()
    H[1:,1:]=h
    H=H.tocsr()
    I=eye(dim,format='csr',dtype=complex)
    L=-1j*(kron(H,I,format='csr')-kron(I,H.T,format='csr'))
    for x in range(N):
        proj=csr_matrix((np.array([1.]),(np.array([x+1]),np.array([x+1]))),shape=(dim,dim),dtype=complex)
        loss=csr_matrix((np.array([1.]),(np.array([0]),np.array([x+1]))),shape=(dim,dim),dtype=complex)
        for jump,rate in ((proj,gamma),(loss,kappa)):
            if rate==0:continue
            jj=jump.getH()@jump
            # row-major vectorisation
            L += rate*(kron(jump,jump.conjugate(),format='csr') - .5*kron(jj,I,format='csr') - .5*kron(I,jj.T,format='csr'))
    return L.tocsr()

def result():
    cases=[]
    for N in (14,26):
        # N=14 is a Z2 twisted two-layer loop with L=7, exactly the 14-cycle.
        h=cyclic_h(N,J)
        if N==14:
            L=N//2
            ht=np.zeros((N,N),complex)
            def idx(x,a):return int(x+a*L)
            for x in range(L-1):
                for a in (0,1):
                    u,v=idx(x,a),idx(x+1,a)
                    ht[u,v]=ht[v,u]=J
            for a in (0,1):
                u,v=idx(L-1,a),idx(0,1-a)
                ht[u,v]=ht[v,u]=J
            err=float(np.max(np.abs(ht-h.toarray())))
            assert err<1e-14,err
            cases.append({'name':'twist_to_double_cover_hamiltonian','error':err})
        for m in (1,3):
            q=2*np.pi*m/N
            s=1.2
            fa=finite_resolvent(N,J,GAMMA,q,s)
            fb=laplace_cycle(q,s,N,J,GAMMA)
            err=float(abs(fa-fb))
            assert err<3e-12,(N,m,err)
            cases.append({'name':f'finite_resolvent_N{N}_m{m}','error':err,'calculated':float(fa.real)})

    # Exact thermodynamic second moment, independently checked on finite cycles
    N=31;h=cyclic_h(N,J);L=one_particle_liouville(h,GAMMA)
    initial=np.zeros(N*N,dtype=complex);initial[0]=1
    coords=np.minimum(np.arange(N),N-np.arange(N)).astype(float)
    for t in (0.3,1.,2.):
        y=expm_multiply(t*L,initial).reshape((N,N))
        p=y.diagonal().real
        m2=float((p*coords**2).sum());pred=float(exact_var(t,J,GAMMA))
        err=abs(m2-pred)
        assert err<5e-11, (t,m2,pred,err)
        cases.append({'name':f'variance_N31_t{t}', 'calculated':m2,'prediction':pred,'error':err})
        # Chebyshev-conjugation ballistic outer probability bound, n>2Jt
        n=np.arange(N); distances=np.minimum(n,N-n)
        outside=distances>2*J*t
        z=distances[outside]/(2*J*t)
        rate=distances[outside]*np.arccosh(z)-np.sqrt(distances[outside]**2-(2*J*t)**2)
        maxviol=float(np.max(p[outside]-np.exp(-2*rate))) if np.any(outside) else 0.
        assert maxviol <2e-12,maxviol
        cases.append({'name':f'pathwise_tail_envelope_N31_t{t}', 'largest_violation':max(0.,maxviol)})

    # Fully independent vacuum-plus-excitation superoperator evolution for +/- code.
    N=12;gamma=0.7;kappa=0.31;t=1.35
    h=cyclic_h(N,J)
    rng=np.random.default_rng(20261112)
    a=rng.normal(size=N)+1j*rng.normal(size=N);a/=np.linalg.norm(a)
    vp=np.r_[1.,a]/np.sqrt(2)
    vm=np.r_[1.,-a]/np.sqrt(2)
    delta=np.outer(vp,vp.conjugate())-np.outer(vm,vm.conjugate())
    fullL=full_liouville(h,gamma,kappa)
    out=expm_multiply(fullL*t,delta.reshape(-1)).reshape((N+1,N+1))
    out=(out+out.conj().T)/2
    trace_norm=float(np.sum(np.abs(np.linalg.eigvalsh(out))))
    prediction=2*np.exp(-(gamma+kappa)*t/2)
    err=abs(trace_norm-prediction)
    assert err<2e-12,(trace_norm,prediction,err)
    cases.append({'name':'full_lindblad_phase_trace_distance','calculated':trace_norm,'prediction':float(prediction),'error':err,'helstrom':(2+trace_norm)/4})

    # Analytic anisotropic d=3 covariance ledger and Fourier-grid independent check
    couplings=np.array([0.65,1.0,1.45])
    k=2*np.pi*np.arange(23)/23
    vs=np.array([-2*j*np.sin(k) for j in couplings])
    c_num=np.array([np.mean(v*v) for v in vs]);c_target=2*couplings**2
    assert_allclose(c_num,c_target,rtol=1e-14,atol=1e-14)
    cases.append({'name':'3d_covariance_C_tensor_diagonal','numeric':c_num.tolist(),'closed_form':c_target.tolist(),'max_error':float(np.max(np.abs(c_num-c_target)))})

    with (RES/'gaussian_transport_verification.json').open('w') as f:
        json.dump({'r02_tests':'PASS','J':J,'gamma':GAMMA,'cases':cases,
            'exact_infinite_lattice_variance':'4 J^2 [ t/gamma -(1-exp(-gamma t))/gamma^2 ]',
            'diffusion_coefficient':'2 J^2/gamma',
            'phase_trace_norm':'2 exp(-(gamma+kappa)t/2)',
            'full_capacity_warning':'No universal many-body capacity conclusion'},f,indent=2)

    # Two comparison panels as separate figures, never chart montage.
    ts=np.logspace(-2,2.3,300)
    fig,ax=plt.subplots(figsize=(7.4,4.6))
    ax.loglog(ts,exact_var(ts,J,0),linewidth=2,label='Clean: ballistic, 2 J$^2$t$^2$')
    for g in (0.2,0.7,2.):
        ax.loglog(ts,exact_var(ts,J,g),label=rf'Dephasing $\gamma/J={g}$')
    ax.set_xlabel('Time $Jt$');ax.set_ylabel('Exact position variance (lattice sites$^2$)')
    ax.set_title('Ballistic-to-diffusive crossover: exact Lindblad moment')
    ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.2,which='both')
    fig.tight_layout();fig.savefig(FIG/'gaussian_crossover.pdf');fig.savefig(FIG/'gaussian_crossover.png',dpi=170)
    plt.close(fig)

    ts=np.linspace(0,15,301)
    fig,ax=plt.subplots(figsize=(7.4,4.6))
    for gamma,kappa in ((0.,0.),(.25,0.),(.25,.12),(.7,.12)):
        v=np.exp(-(.5*(gamma+kappa))*ts)
        ax.plot(ts,(1+v)/2,label=rf'$\gamma={gamma},\ \kappa={kappa}$')
    ax.set_ylim(.49,1.025);ax.set_xlabel('Time $t$ (units $J=1$)')
    ax.set_ylabel(r'Optimal $\pm$ phase-bit discrimination success')
    ax.set_title('Exact phase-code visibility ceiling (all output sites)')
    ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.2)
    fig.tight_layout();fig.savefig(FIG/'phase_visibility.pdf');fig.savefig(FIG/'phase_visibility.png',dpi=170)
    plt.close(fig)

    with (RES/'gaussian_transport_verification.txt').open('w') as f:
        f.write('R02 TESTS PASS\n')
        for c in cases:f.write(json.dumps(c)+'\n')
    print('R02 TESTS PASS: %d independent checks, worst direct numeric error %.3e' %
        (len(cases), max(c.get('error',0) for c in cases)))
    print('Phase-code complete-Lindbladian trace distance:',trace_norm)
    print('Reference exact value:',prediction)
    print('Free packet diffusion tensor:',np.diag(c_target/GAMMA))

if __name__=='__main__':result()
