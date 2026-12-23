#!/usr/bin/env python3
"""R12 independent finite-dimensional checks. No theorem is inferred from numerics.

All energies use hbar=1; logical and gauge Hilbert factors are stored as
H_logical tensor H_gauge. This is unitarily equivalent to the R6 CNOT encoding.
"""
import json
import math
import os
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp

OUT = Path(__file__).resolve().parents[1] / 'results' / 'verification_r12.json'
I2=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],dtype=complex)
Z=np.diag([1,-1]).astype(complex)


def kron_list(lst):
    z=np.array([[1]],dtype=complex)
    for op in lst: z=np.kron(z,op)
    return z


def site_op(a,i,n):
    return kron_list([a if j==i else I2 for j in range(n)])


def logical(n,J,g,h):
    d=2**n; ret=np.zeros((d,d),complex)
    zz=[site_op(Z,i,n) for i in range(n)]
    xx=[site_op(X,i,n) for i in range(n)]
    for i in range(n):
        ret+=J*zz[i]@zz[(i+1)%n]+g*xx[i]+h*zz[i]
    return ret,zz


def gauge(n,q,k):
    d=2**n; ret=np.zeros((d,d),complex)
    zz=[site_op(Z,i,n) for i in range(n)]
    xx=[site_op(X,i,n) for i in range(n)]
    for i in range(n): ret+=q*zz[i]+k*zz[i]@zz[(i+1)%n]
    kx=.5*sum(xx)
    kz=.5*sum(np.eye(d)-zz[i] for i in range(n))
    # exact gauge holonomy: product of all site Pauli Z operators
    M=np.eye(d,dtype=complex)
    for op in zz: M=M@op
    return ret,zz,kx,kz,M


def energy_curve(n,J,g,h,beta,eps,q=.27,k=.15,times=None):
    H,Zl=logical(n,J,g,h)
    vals,vec=np.linalg.eigh(H)
    weights=np.exp(-beta*(vals-min(vals)))
    rho=(vec*weights)@vec.conj().T/weights.sum()
    el0=np.trace(rho@H).real
    if times is None: times=np.linspace(0,16,81)
    # Gauge sector mixture; gauge interactions may be strong but commute with the Z fields.
    result=[]
    for bmask in range(2**n):
        b=np.array([1 if (bmask>>r)&1==0 else -1 for r in range(n)],float)
        hs=H+sum(eps[r]*b[r]*Zl[r] for r in range(n))
        ev,U=np.linalg.eigh(hs)
        rho_eig=U.conj().T@rho@U
        h_eig=U.conj().T@H@U
        # rho(t)_ij=rho_eig_ij exp[-i(Ei-Ej)t]
        de=ev[:,None]-ev[None,:]
        # Tr rho(t) H = sum_ij rho_ij(t) H_ji
        contrib=np.array([(rho_eig*np.exp(-1j*de*t)*h_eig.T).sum().real for t in times])
        result.append(contrib)
    delta=np.mean(result,axis=0)-el0
    exact_bound=sum(math.log(math.cosh(2*beta*float(v))) for v in eps)/(beta*n)
    quadratic_bound=2*beta*sum(float(v)**2 for v in eps)/n
    assert np.min(delta)>=-3e-12, (n,np.min(delta))
    assert np.max(delta/n)<=exact_bound+3e-12, (np.max(delta/n),exact_bound)
    assert exact_bound <=quadratic_bound+2e-14
    return {"n_rungs":n,"beta":beta,"eps":list(map(float,eps)),
            "times":list(map(float,times)),"energy_density_change":list(map(float,delta/n)),
            "max_energy_density_change":float(np.max(delta/n)),
            "exact_log_cosh_upper_bound":float(exact_bound),
            "quadratic_upper_bound":float(quadratic_bound)}


def independent_lab_test():
    n=3; J=.61;g=.43;h=.17; q=.27;k=.15
    eps=np.array([.26,-.19,.31]); omega=18.; amp=.35
    T=2*np.pi/omega
    Hl,Zl=logical(n,J,g,h)
    Hg,Zg,Kx,Kz,M=gauge(n,q,k)
    il=np.eye(2**n,dtype=complex); ig=il
    V=sum(eps[r]*np.kron(Zl[r],Zg[r]) for r in range(n))
    H=np.kron(Hl,ig)+np.kron(il,Hg)+V
    Mbig=np.kron(il,M)
    assert np.linalg.norm(Mbig@H-H@Mbig)<1e-11
    rng=np.random.default_rng(20261124)
    psi=rng.normal(size=2**(2*n))+1j*rng.normal(size=2**(2*n))
    psi=psi/np.linalg.norm(psi)
    def angles(t):
        x=omega*t
        theta=.5*x-.5*np.sin(x)
        phi=amp*(1-np.cos(x))
        dtheta=.5*omega*(1-np.cos(x))
        dphi=amp*omega*np.sin(x)
        return theta,phi,dtheta,dphi
    def gaugeG(t):
        th,ph,_,_=angles(t)
        Rx=expm(-1j*ph*Kx)
        Rz=expm(-1j*th*Kz)
        return Rx@Rz,Rx
    def G(t): return np.kron(il,gaugeG(t)[0])
    def Hlab(t):
        Gg,Rx=gaugeG(t)
        _,_,dth,dph=angles(t)
        GG=np.kron(il,Gg)
        return GG@H@GG.conj().T+np.kron(il,dph*Kx+dth*(Rx@Kz@Rx.conj().T))
    comm_lab=np.linalg.norm(Hlab(.21*T)@Hlab(.39*T)-Hlab(.39*T)@Hlab(.21*T))
    assert comm_lab>1e-3
    periodic=np.linalg.norm(Hlab(.231*T)-Hlab(1.231*T))
    endpoint=np.linalg.norm(Hlab(2*T)-H)
    print('periodicity',periodic,'boundary',endpoint,flush=True)
    assert periodic<5e-12 and endpoint<5e-12
    def rhs(t,y): return -1j*Hlab(t)@y
    sol=solve_ivp(rhs,(0,2*T),psi,method='DOP853',atol=1e-12,rtol=1e-12)
    psi_ref=G(2*T)@expm(-1j*2*T*H)@psi
    prop_res=np.linalg.norm(sol.y[:,-1]-psi_ref)
    # At boundaries H_lab=H and [M,H]=0, so physical work is zero by exact conservation.
    E0=np.vdot(psi,Hlab(0)@psi).real
    E2=np.vdot(psi_ref,Hlab(2*T)@psi_ref).real
    work_res=abs(E2-E0)
    bare_E0=np.vdot(psi,np.kron(Hl,ig)@psi).real
    bare_E2=np.vdot(psi_ref,np.kron(Hl,ig)@psi_ref).real
    # A fully independent T^3 phase loop, not a periodic Floquet drive
    Omeg=omega*np.array([1,np.sqrt(2),np.sqrt(3)])
    aa=np.array([.15,.11,.08]);t=.93
    f=np.sum(aa*(1-np.cos(Omeg*t)))
    fd=np.sum(aa*Omeg*np.sin(Omeg*t))
    Gq=np.kron(il,expm(-1j*f*Kx))
    Hq=Gq@H@Gq.conj().T+fd*np.kron(il,Kx)
    assert np.linalg.norm(Hq-Hq.conj().T)<1e-12
    print('propagator residual',prop_res,'work residual',work_res,flush=True)
    assert prop_res<3e-9 and work_res<1e-10
    return {"hilbert_dimension":64,"omega":omega,"T":T,"J":J,"g":g,"h":h,
            "control_amplitude":amp,"gauge_q":q,"gauge_k":k,
            "holonomy_commutator_fro":float(np.linalg.norm(Mbig@H-H@Mbig)),
            "periodicity_fro":float(periodic),"endpoint_fro":float(endpoint),
            "noncommuting_lab_hamiltonian_commutator_fro":float(comm_lab),
            "direct_vs_exact_state_l2":float(prop_res),
            "two_cycle_exact_work_residual":float(work_res),
            "arbitrary_state_logical_reference_energy_change_over_two_cycles":float(bare_E2-bare_E0),
            "quasiperiodic_hamiltonian_hermiticity_fro":float(np.linalg.norm(Hq-Hq.conj().T)),
            "quasiperiodic_frequencies":list(map(float,Omeg))}


def relative_entropy_test():
    # Compute quantum relative entropy independently from traces and the matrix logarithm.
    n=3; beta=.82; eps=[.26,-.19,.31];t=3.7
    Hl,Zl=logical(n,.61,.43,.17)
    Hg,Zg,_,_,_=gauge(n,.27,.15)
    W=np.kron(Hl,np.eye(2**n))+np.kron(np.eye(2**n),Hg)
    H=W+sum(eps[r]*np.kron(Zl[r],Zg[r]) for r in range(n))
    rho_l=expm(-beta*Hl);rho_l=rho_l/np.trace(rho_l)
    rho0=np.kron(rho_l,np.eye(2**n)/(2**n))
    U=expm(-1j*t*H);rhot=U@rho0@U.conj().T
    dE=np.trace((rhot-rho0)@np.kron(Hl,np.eye(2**n))).real
    e0,U0=np.linalg.eigh(rho0);et,Ut=np.linalg.eigh(rhot)
    log0=(U0*np.log(e0))@U0.conj().T
    logt=(Ut*np.log(np.maximum(et,1e-16)))@Ut.conj().T
    D=np.trace(rhot@(logt-log0)).real
    resid=abs(D-beta*dE)
    print('relative entropy equality residual',resid,flush=True)
    assert resid<2e-10
    return {"beta":beta,"t":t,"energy_change":float(dE),
            "relative_entropy":float(D),"D_minus_beta_energy":float(resid)}


def gaussian_certificate():
    rng=np.random.default_rng(11242026)
    sigma=.18;beta=.82;n=20;x=np.log(1000)
    eps=rng.normal(0,sigma,n)
    ss=sum(eps*eps)
    bound=sigma**2*(n+2*np.sqrt(n*x)+2*x)
    sample_logcosh=sum(np.log(np.cosh(2*beta*eps)))/(beta*n)
    sample_quad=2*beta*ss/n
    probabilistic_envelope=2*beta*sigma**2*(1+2*np.sqrt(x/n)+2*x/n)
    assert sample_logcosh<=sample_quad+1e-12
    return {"n_rungs":n,"sigma":sigma,"confidence":1-np.exp(-x),
            "sample_sum_eps_squared":float(ss),"chi_square_threshold":float(bound),
            "sample_log_cosh_energy_envelope":float(sample_logcosh),
            "sample_quadratic_energy_envelope":float(sample_quad),
            "simultaneous_all_time_confidence_energy_envelope":float(probabilistic_envelope),
            "sample_inside_high_confidence_event":bool(ss<=bound)}


def main():
    os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
    rs={"version":"R12","origin":"finite Hilbert calculations corroborate separate analytic theorems",
        "thermodynamic_uniform_theorem_not_numerically_proved":True,
        "runs":[energy_curve(3,.61,.43,.17,.82,[.26,-.19,.31]),
                energy_curve(4,.61,.43,.17,.82,[.26,-.19,.31,-.21])],
        "lab":independent_lab_test(),"relative_entropy":relative_entropy_test(),
        "gaussian":gaussian_certificate()}
    OUT.write_text(json.dumps(rs,indent=2,ensure_ascii=False)+"\n")
    print('R12 PASS', OUT)
    print('max heating (L3)',rs['runs'][0]['max_energy_density_change'])
    print('deterministic bound (L3)',rs['runs'][0]['exact_log_cosh_upper_bound'])
    print('lab state error',rs['lab']['direct_vs_exact_state_l2'])

if __name__=='__main__': main()
