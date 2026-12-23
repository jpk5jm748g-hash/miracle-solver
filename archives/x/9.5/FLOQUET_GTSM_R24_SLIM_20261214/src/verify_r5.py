#!/usr/bin/env python3
"""R5 exact exchange-even/odd decomposition, improved local norm and rigorous bound checks.

Numerical checks are floating-point cross checks, not computer-assisted interval proofs.
"""
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from verify_r4 import model, X, Y, Z, I2, one, local2, comm, ex, random_state

ROOT = Path(__file__).resolve().parents[1]
L = 3


def kron2(a,b): return np.kron(a,b)

SWAP2 = 0.5*(np.eye(4, dtype=complex)+kron2(X,X)+kron2(Y,Y)+kron2(Z,Z))
K2 = 0.5*(np.eye(4)-SWAP2)


def embed_rung(a,r):
    """Place a general 4x4 two-qubit operator on rung r of L=3."""
    out=np.array([[1]],dtype=complex)
    for q in range(L): out=np.kron(out, a if q == r else np.eye(4,dtype=complex))
    return out


def make_model():
    base=model(L=L, J=0.7, h=0.6, delta=0.2)
    eps=.40
    Eplus=[]; Eminus=[]; epnorm=[]; emnorm=[]; localprojections=[]
    for r in range(L):
        a=(.13+.03*r) * (kron2(X,I2)+kron2(I2,X))/2
        b=(.04-.008*r)*kron2(Z,Z)
        c=.025*(r+1)*kron2(X,X)
        P=a+b+c
        w=np.array([.9, .55-.14*r, (-1)**r*.28]);
        N=(w[0]*(kron2(Z,I2)-kron2(I2,Z))/2
           +w[1]*(kron2(Y,I2)-kron2(I2,Y))/2
           +w[2]*(kron2(X,Z)-kron2(Z,X))/2)
        N=eps*(.92-.14*r)*N/np.linalg.norm(N,ord=2)
        e0=P+N
        pp=(e0+SWAP2@e0@SWAP2)/2
        nn=(e0-SWAP2@e0@SWAP2)/2
        assert np.linalg.norm(pp-P,ord=2) < 1e-13
        assert np.linalg.norm(nn-N,ord=2) < 1e-13
        assert np.linalg.norm(comm(K2,pp),ord=2)<1e-13
        assert np.linalg.norm(SWAP2@nn@SWAP2+nn,ord=2)<1e-13
        Eplus.append(embed_rung(pp,r));Eminus.append(embed_rung(nn,r))
        epnorm.append(float(np.linalg.norm(pp,ord=2)))
        emnorm.append(float(np.linalg.norm(nn,ord=2)))
        localprojections.append((pp,nn))
    Hp=base['H0']+sum(Eplus)
    Odd=sum(Eminus);Q=1j*comm(base['K'],Odd)
    j=base['j']+max(epnorm); eps=max(emnorm)
    assert np.linalg.norm(comm(base['K'],Hp),ord=2)<1e-12
    assert np.linalg.norm(comm(Hp,Odd),ord=2)>0.1
    return {**base, 'H':Hp,'Odd':Odd,'Qgen':Q, 'eplus':max(epnorm), 'eps':eps,
            'jp':j,'rung_odd_norms':emnorm,'rung_even_norms':epnorm,
            'localprojections':localprojections}


def coeff(j,eps,old=False):
    J=j+(np.sqrt(2) if old else 1.0)*eps
    return ((30*(1+np.pi)/np.pi**2)*eps*j*j*J
            +(18*(2+np.pi+np.pi**2)/np.pi**3)*eps*eps*j*J)


def w_safe(j,eps,T):
    p=np.pi
    return (6*j+27*eps*j*T/p+48*eps*j*j*T*T*(1/p**2+1/p)
            +216*eps*eps*j*T*T*(9/(32*p*p)+1/(8*p)))


def run():
    m=make_model(); H=m['H'];K=m['K'];Odd=m['Odd'];Q=m['Qgen'];j=m['jp'];eps=m['eps'];
    psi=random_state(m['dim'],20261117)
    operator_errors=[]
    for r,(pp,nn) in enumerate(m['localprojections']):
        q=1j*comm(K2,nn)
        opn=float(np.linalg.norm(nn,ord=2))
        for th in (.14, 1., np.pi/2, 3.1, 5.9):
            rot=expm(1j*th*K2)@nn@expm(-1j*th*K2)
            form=np.cos(th)*nn+np.sin(th)*q
            operator_errors.append(float(np.linalg.norm(rot-form,ord=2)))
            assert abs(np.linalg.norm(form,ord=2)-opn)<2e-13
            assert np.linalg.norm(rot-form,ord=2)<2e-13
    result={'version':'R5','date_KST':'2026-11-17','L':L,'n_qubits':m['n'],
            'base_j':m['j'],'even_local_norm_eplus':m['eplus'],
            'odd_local_norm_epsilon':eps,'reference_j_plus':j,
            'new_C':coeff(j,eps),'old_sqrt2_C':coeff(j,eps,old=True),
            'new_constant_fraction':coeff(j,eps)/coeff(j,eps,old=True),
            'odd_eigen_norm_invariance_max_matrix_error':max(operator_errors),
            'site_rung_odd_norms':m['rung_odd_norms'],
            'site_rung_even_norms':m['rung_even_norms'],
            'scan':[], 'stationary':[], 'control_calibration':{}}
    d=m['dim'];I=np.eye(d,dtype=complex)
    # Deterministic finite-dimensional exact matrix-exponential stroboscopic test.
    for omega in (24.,48.,96.,192.,384.):
        T=2*np.pi/omega;amp=4*np.pi/T
        U=expm(-1j*(H+Odd-amp*K)*T/2)@expm(-1j*(H+Odd+amp*K)*T/2)
        U0=expm(-1j*H*T)
        delta=float(np.linalg.norm(U-U0,ord=2))
        a=L*(j+eps)*T
        bound=a**3*np.exp(a)/3
        assert delta<=bound+2e-13,('prop',omega,delta,bound)
        cycles=[]
        for n in (1,2,4):
            final=np.linalg.matrix_power(U,n)@psi
            density_change=abs(ex(final,H)-ex(psi,H))/L
            drift_bound=coeff(j,eps)*T*T*(n*T)
            assert density_change<=drift_bound+1e-11,(omega,n,density_change,drift_bound)
            cycles.append({'n':n,'abs_reference_energy_density_drift':density_change,
                           'proven_bound':drift_bound})
        result['scan'].append({'omega':omega,'T':T,'period_unitary_error':delta,
                               'Dyson_order3_error_bound':bound,'cycles':cycles})
        # Initial energy eigenstate (stationary under the reference generator)
        if omega>=96:
            e,v=np.linalg.eigh(H);ket=v[:,d//3];final=U@ket
            init=float(np.real(e[d//3])); end=ex(final,H)
            drift=abs(end-init)/L
            eigen_bound=(2*j)*(bound**2)
            assert drift<=eigen_bound+1e-11,(omega,drift,eigen_bound)
            result['stationary'].append({'omega':omega,'eigenstate_reference_density_drift':drift,
                                         'finite_volume_T6_upper':eigen_bound})
    # Exact phase miscalibration test, at fixed 4% absolute control-amplitude error.
    omega=48.;T=2*np.pi/omega;u_star=.04
    psi_noisy=psi.copy();
    for start,end,sgn in ((0,T/2,1.),(T/2,T,-1.),(T,3*T/2,1.),(3*T/2,2*T,-1.)):
        def rhs(t,state):
            u=u_star*np.cos(omega*t)
            return -1j*(H@state+Odd@state+(sgn*4*np.pi/T+u)*(K@state))
        sol=solve_ivp(rhs,(start,end),psi_noisy,method='DOP853',rtol=3e-11,atol=4e-13,max_step=T/160)
        assert sol.success
        psi_noisy=sol.y[:,-1]
    drift=abs(ex(psi_noisy,H)-ex(psi,H))/L
    tf=2*T
    calib_upper=(coeff(j,eps)*T*T + eps*w_safe(j,eps,T)*u_star*T/4)*tf
    assert drift<=calib_upper+1e-10,(drift,calib_upper)
    result['control_calibration']={'omega':omega,'cycles':2,
        'control_offset_function':'u_star*cos(omega*t), zero cycle mean',
        'u_star':u_star,'numerical_energy_density_drift':drift,
        'proved_phase_path_bound':calib_upper,
        'W5_conservative':w_safe(j,eps,T)}
    f=ROOT/'results'/'verification_r5.json';f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(result,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps({'C5':result['new_C'],'old_C':result['old_sqrt2_C'],
       'percent_improvement':100*(1-result['new_constant_fraction']),
       'tested_frequencies':[r['omega'] for r in result['scan']],
       'max_parity_projection_error':max(operator_errors),
       'phase_calibration_test':result['control_calibration']},indent=2))

if __name__=='__main__':run()
