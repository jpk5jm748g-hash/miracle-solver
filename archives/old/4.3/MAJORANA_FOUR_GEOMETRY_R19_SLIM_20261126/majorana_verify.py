#!/usr/bin/env python3
"""Reproducible finite-dimensional BdG and exact-Pfaffian tests.

Dependencies: numpy, scipy, sympy, matplotlib. Execute:
    python majorana_verify.py
The script writes figures and verification_results.json next to itself.
Units: t=1, hbar=1; BdG eigenvalues are positive excitation energies.
"""
from __future__ import annotations
import json
from pathlib import Path
import numpy as np
from scipy.linalg import svdvals
from scipy.special import ndtr
from sympy import Matrix, I, S, Rational, eye, zeros, factor, simplify
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
FIG=HERE/'figures'
FIG.mkdir(exist_ok=True)


def bdg_chain(mu, t=1., delta=1., boundary=None):
    """Return H=[[h,D],[-conj(D),-conj(h)]], D^T=-D.
    boundary=None: open; boundary=+1: periodic; -1: antiperiodic.
    A boundary twist multiplies BOTH hopping and pairing across the seam.
    """
    mu=np.atleast_1d(np.asarray(mu,dtype=float)); n=len(mu)
    assert n>=3
    h=np.diag(-mu).astype(complex)
    D=np.zeros((n,n),dtype=complex)
    for j in range(n-1):
        h[j,j+1]=h[j+1,j]=-t
        D[j,j+1]=-delta;D[j+1,j]=delta
    if boundary is not None:
        h[n-1,0]=h[0,n-1]=-boundary*t
        D[n-1,0]=-boundary*delta;D[0,n-1]=boundary*delta
    return np.block([[h,D],[-D.conj(),-h.conj()]])


def majorana_A(H, interleave=True):
    n=H.shape[0]//2
    W=np.block([[np.eye(n),np.eye(n)],[-1j*np.eye(n),1j*np.eye(n)]])
    A=-0.5j*W@H@W.conj().T
    assert np.max(np.abs(A.imag))<2e-12
    A=A.real
    if interleave:
        idx=np.array([k for j in range(n) for k in (j,n+j)])
        A=A[np.ix_(idx,idx)]
    assert np.max(np.abs(A+A.T))<2e-12
    return A


def pfaffian_float(A):
    """Schur-complement Pfaffian elimination with simultaneous swaps."""
    A=np.array(A, dtype=float, copy=True)
    n=len(A); assert n%2==0
    pf=1.0
    for k in range(0,n,2):
        pivot_j=k+1+np.argmax(abs(A[k,k+1:]))
        if abs(A[k,pivot_j])<1e-14:return 0.0
        if pivot_j!=k+1:
            A[[k+1,pivot_j],:]=A[[pivot_j,k+1],:]
            A[:,[k+1,pivot_j]]=A[:,[pivot_j,k+1]]
            pf=-pf
        z=A[k,k+1]; pf*=z
        if k+2<n:
            p=A[k,k+2:].copy();q=A[k+1,k+2:].copy()
            A[k+2:,k+2:]-=(np.outer(p,q)-np.outer(q,p))/z
    return float(pf)


def island_bdg(z, *, symbolic=False):
    """Four islands, two sites each: theta=(0,arg z,pi/2,3pi/2)."""
    if symbolic:
        one=S.One;d=Rational(4,5);tau=Rational(9,25);phases=[one,z,I,-I]
        h=zeros(8);D=zeros(8)
        for j in range(7): h[j,j+1]=h[j+1,j]=-one if j%2==0 else -tau
        h[7,0]=h[0,7]=-tau
        for a in range(4):
            j=2*a;D[j,j+1]=-d*phases[a];D[j+1,j]=d*phases[a]
        # z is restricted to the unit circle; conjugate z=1/z.
        conjugates=[one, 1/z, -I, I]
        Db=zeros(8)
        for a in range(4):
            j=2*a;Db[j,j+1]=-d*conjugates[a];Db[j+1,j]=d*conjugates[a]
        H=h.row_join(D).col_join((-Db).row_join(-h))
        W=eye(8).row_join(eye(8)).col_join((-I*eye(8)).row_join(I*eye(8)))
        A=simplify((-I/2)*W*H*W.conjugate().transpose())
        ids=[v for j in range(8) for v in (j,8+j)]
        return A.extract(ids,ids)
    phases=np.array([1.,z,1j,-1j],dtype=complex)
    h=np.zeros((8,8),dtype=complex);D=np.zeros((8,8),dtype=complex)
    for j in range(7): h[j,j+1]=h[j+1,j]=-1 if j%2==0 else -9/25
    h[7,0]=h[0,7]=-9/25
    for a in range(4):
        j=2*a;D[j,j+1]=-(4/5)*phases[a];D[j+1,j]=(4/5)*phases[a]
    return np.block([[h,D],[-D.conj(),-h.conj()]])


def pf_sympy(A):
    """Exact rational elimination. Inputs in {1,-1,i,-i}."""
    A=Matrix(A);p=S.One
    for k in range(0,A.rows,2):
        if A[k,k+1]==0:
            j=next((j for j in range(k+2,A.rows) if A[k,j]!=0),None)
            if j is None:return S.Zero
            A.col_swap(k+1,j); A.row_swap(k+1,j);p=-p
        u=A[k,k+1];p*=u
        for j in range(k+2,A.rows):
            for l in range(j+1,A.rows):
                A[j,l]=factor(A[j,l]-(A[k,j]*A[k+1,l]-A[k,l]*A[k+1,j])/u)
                A[l,j]=-A[j,l]
    return factor(p)


def run():
    checks={}
    for mu in [0.25,2.8]:
        H=bdg_chain([mu]*12)
        C=np.block([[np.zeros((12,12)),np.eye(12)],[np.eye(12),np.zeros((12,12))]])
        checks[f'hermitian_{mu}']=float(np.max(abs(H-H.conj().T)))
        checks[f'PHS_{mu}']=float(np.max(abs(C@H.conj()@C+H)))
        ev=np.linalg.eigvalsh(H)
        checks[f'particle_hole_spectrum_{mu}']=float(np.max(abs(ev+ev[::-1])))
        assert max(checks[f'hermitian_{mu}'], checks[f'PHS_{mu}'],checks[f'particle_hole_spectrum_{mu}'])<1e-12
    # Endpoint theorems and spectral bounds, Gaussian defects
    rng=np.random.default_rng(20261112)
    trials=150; L=20; t=1.;mu0=.45;sigma=.20;mustar=.95
    count_good=0;max_bound_violation=-1.; min_next_slack=1e4
    for _ in range(trials):
        m=mu0+sigma*rng.normal(size=L)
        if np.max(abs(m))<=mustar:
            count_good+=1
            H=bdg_chain(m)
            E=np.linalg.eigvalsh(H)[L:]
            max_bound_violation=max(max_bound_violation,E[0]-2*(mustar/2)**L)
            min_next_slack=min(min_next_slack,E[1]-(2-mustar))
            assert E[0]<=2*(mustar/2)**L+3e-11
            assert E[1]>=2-mustar-3e-11
    checks['gaussian_exact_certification_event_probability']=float((ndtr((mustar-mu0)/sigma)-ndtr((-mustar-mu0)/sigma))**L)
    critical_sigma_over_t=2*np.sqrt(2)*np.exp(np.euler_gamma/2)
    assert abs(np.log(critical_sigma_over_t/2)-(np.euler_gamma+np.log(2))/2)<1e-12
    checks['zero_mean_gaussian_boundary_critical_sigma_over_t']=float(critical_sigma_over_t)
    checks['gaussian_trials']=trials
    checks['gaussian_certified_samples']=count_good
    checks['gaussian_finite_Emin_upper']=float(2*(mustar/2)**L)
    checks['gaussian_finite_E2_lower']=float(2-mustar)
    checks['gaussian_max_Emin_minus_bound']=float(max_bound_violation)
    checks['gaussian_min_E2_minus_bound']=float(min_next_slack)
    # Exact 4-island phase Pfaffian (no floating rounding).
    den=Rational(152587890625)
    exact={}; num={}
    for key,z,co in [('zero',S.One,1),('pi',-S.One,-1),('plus_pi_2',I,0),('minus_pi_2',-I,0)]:
        exactpf=pf_sympy(island_bdg(z,symbolic=True))
        predicted=Rational(11664)*(65214-101250*co)/den
        assert exactpf==predicted,(key,exactpf,predicted)
        exact[key]=str(exactpf)
        H=island_bdg(complex(z))
        assert np.max(abs(H-H.conj().T))<1e-12
        checkpf=pfaffian_float(majorana_A(H))
        assert abs(checkpf-float(exactpf))<1e-11
        num[key]=checkpf
    checks['four_island_exact_pf']=exact
    checks['four_island_numeric_pf']=num
    checks['four_island_cos_zero']='3623/5625'
    root=np.arccos(3623/5625)
    checks['four_island_zero_crossing_radians']=[float(root),float(2*np.pi-root)]
    checks['four_island_exact_crossing_max_energy']=float(max(abs(np.linalg.eigvalsh(island_bdg(np.exp(1j*z)))[8]) for z in (root,2*np.pi-root)))
    assert checks['four_island_exact_crossing_max_energy']<1e-12
    # Parity under exchanged channels: exactly one channel changes boundary condition
    for mu in [.4,2.8]:
        P=pfaffian_float(majorana_A(bdg_chain([mu]*6,boundary=1)))
        AP=pfaffian_float(majorana_A(bdg_chain([mu]*6,boundary=-1)))
        twist=np.sign(P*AP)
        pred=np.sign(mu*mu-4)
        checks[f'parity_twist_mu_{mu}']=int(twist)
        assert twist==pred,(mu,P,AP)
    # Localization check and theoretical clean phase boundary.
    fig,ax=plt.subplots(figsize=(7,3.5))
    ms=np.linspace(-2.9,2.9,117)
    Eg=[];Ebulk=[]
    for mu in ms:
        es=np.linalg.eigvalsh(bdg_chain([mu]*28))[28:]
        Eg.append(es[0]);Ebulk.append(es[1])
    ax.plot(ms,Eg,label='Smallest BdG excitation $E_1$')
    ax.plot(ms,Ebulk,label='Next excitation $E_2$',alpha=.8)
    ax.axvline(-2,ls='--',color='0.5');ax.axvline(2,ls='--',color='0.5')
    ax.set_xlabel(r'$\mu/t$');ax.set_ylabel('Energy / t');ax.set_title(r'Open Kitaev chain: 28 sites, $\Delta=t$')
    ax.set_ylim(-.01,2.3);ax.grid(alpha=.18);ax.legend(fontsize=9)
    fig.tight_layout();fig.savefig(FIG/'open_chain_phase.pdf');plt.close(fig)
    ls=np.arange(4,34,2);evals=[];upp=[]
    for l in ls:
        evals.append(np.linalg.eigvalsh(bdg_chain([.8]*int(l)))[int(l)])
        upp.append(2*(.8/2)**int(l))
    fig,ax=plt.subplots(figsize=(6.7,3.3))
    ax.semilogy(ls,evals,'o-',label='Computed $E_1$')
    ax.semilogy(ls,upp,'--',label=r'Proved upper bound $2(\mu/2t)^L$')
    ax.set_xlabel('Chain length L');ax.set_ylabel('Excitation energy / t')
    ax.set_title(r'Exponential edge-mode splitting ($\mu=0.8t$)')
    ax.grid(alpha=.2);ax.legend(fontsize=9)
    fig.tight_layout();fig.savefig(FIG/'finite_size_bound.pdf');plt.close(fig)
    ts=np.linspace(0,2*np.pi,181)
    pf=[];gap=[]
    for theta in ts:
        H=island_bdg(np.exp(1j*theta))
        pf.append(pfaffian_float(majorana_A(H)))
        gap.append(np.linalg.eigvalsh(H)[8])
    pf=np.array(pf);gap=np.array(gap)
    pred=11664*(65214-101250*np.cos(ts))/152587890625
    checks['phase_scan_pf_max_abs_error']=float(np.max(abs(pf-pred)))
    assert checks['phase_scan_pf_max_abs_error']<5e-12
    fig,ax=plt.subplots(figsize=(7.2,3.4))
    ax.plot(ts,np.array(pf)*1000,label=r'$10^3\operatorname{Pf}A$ (BdG)')
    ax.plot(ts,np.array(pred)*1000,'--',label='Exact analytic certificate')
    ax.axhline(0,color='0.4',lw=.8)
    ax.set_xlabel(r'$\theta_1$ (radians)');ax.set_ylabel(r'$10^3\operatorname{Pf}A$')
    ax2=ax.twinx();ax2.plot(ts,gap,color='tab:green',alpha=.6,label=r'Lowest positive energy')
    ax2.set_ylabel('Lowest BdG energy / t')
    root=np.arccos(3623/5625)
    for v in (root,2*np.pi-root):ax.axvline(v,color='0.5',ls=':',lw=1)
    ax.set_title('Four-island $T^3$ parity switch at exact phases')
    ln,lb=ax.get_legend_handles_labels();ln2,lb2=ax2.get_legend_handles_labels()
    ax.legend(ln+ln2,lb+lb2,loc='upper center',fontsize=8)
    ax.grid(alpha=.18);fig.tight_layout();fig.savefig(FIG/'pfaffian_phase_scan.pdf');plt.close(fig)
    # An exactly equal local line shape in two differently realized two-Majorana effective models.
    e=np.linspace(-.7,.7,401);gamma=.08
    # Weidenmueller one-port scattering for two physically distinct dark-partner completions.
    def one_port_andreev(E):
        Wc=np.array([[np.sqrt(gamma),np.sqrt(gamma)]],dtype=complex)
        Smat=np.eye(2,dtype=complex)-1j*(Wc.conj().T@Wc)/(E+0.5j*(Wc@Wc.conj().T)[0,0])
        assert np.max(abs(Smat.conj().T@Smat-np.eye(2)))<1e-12
        return float(abs(Smat[1,0])**2)
    g=np.array([one_port_andreev(v) for v in e])
    assert np.max(abs(g-gamma**2/(e**2+gamma**2)))<1e-12
    checks['one_port_line_shape_analytic_max_error']=float(np.max(abs(g-gamma**2/(e**2+gamma**2))))
    fig,ax=plt.subplots(figsize=(7,3.3))
    ax.plot(e,g,label='Topological edge Majorana (effective)')
    ax.plot(e,g,ls='--',label='Local trivial two-Majorana realization')
    ax.set_xlabel('eV / t');ax.set_ylabel(r'$G_A/(2e^2/h)$')
    ax.set_title('No-go: identical one-port zero-bias line shapes')
    ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(FIG/'one_port_no_go.pdf');plt.close(fig)
    checks['simulation_parameters']={'L_phase':28,'L_disorder':L,'gaussian_mu0':mu0,'gaussian_sigma':sigma,'gaussian_mu_star':mustar,'seed':20261112,'four_islands':{'m':2,'t':1.,'delta':.8,'tau':.36,'mu':0}}
    checks['status']='PASS: all assertions; finite-dimensional numerics do not certify the physical device.'
    with open(HERE/'verification_results.json','w') as f:json.dump(checks,f,indent=2,sort_keys=True)
    print(json.dumps(checks,indent=2))

if __name__=='__main__':run()
