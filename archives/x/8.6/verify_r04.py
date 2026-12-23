"""Independent floating-point diagnostics; exact enclosures are in r04_certificate.py."""
import json, platform
from pathlib import Path
import numpy as np
import scipy
from scipy.linalg import expm, solve_continuous_lyapunov, eigh
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent

def film(tau,d):
    en=.8;ep=1-8.45**2/(en**2+1j*en*.6582119569/tau);m=np.sqrt(ep);z=np.exp(2j*np.pi*m*d)
    # unknown r,a,b,t; a at left interface, b at right interface
    M=np.array([[1,-1,-z,0],[-1,-m,m*z,0],[0,z,1,-1],[0,m*z,-m,-1]],complex)
    r,a,b,t=np.linalg.solve(M,[-1,-1,0,0]);R,T=abs(r)**2,abs(t)**2
    # Poynting integral 2*pi*Im(eps) int |E|^2 dx, x=z/lambda
    from scipy.integrate import quad
    A=2*np.pi*ep.imag*quad(lambda x:abs(a*np.exp(2j*np.pi*m*x)+b*np.exp(2j*np.pi*m*(d-x)))**2,0,d,epsabs=1e-13)[0]
    err=abs(R+T+A-1);assert err<3e-13
    return dict(tau=tau,d=d,R=R,T=T,A=A,ledger_error=err)

def cycle():
    g=1.;gb=.001;gd=1e-6;k=2.;kp=1.999;gs=100.;Tw=Tr=32.;Ts=100.
    # b,d,a ; d is decoupled at write/read, a is explicit damped cavity/pseudomode
    B=-np.diag([gb,gd,k])/2-1j*g*np.array([[0,0,1],[0,0,0],[1,0,0]])
    C=np.array([[0,0,np.sqrt(kp)]],complex);Q=C.conj().T@C
    U=expm(B*Tw)
    Gw0=solve_continuous_lyapunov(B,-Q);Gr0=solve_continuous_lyapunov(B.conj().T,-Q)
    Gw=Gw0-U@Gw0@U.conj().T;Gr=Gr0-U.conj().T@Gr0@U
    # full bright->dark and reverse swaps, cavity decoupled but lossy
    H=gs*np.array([[0,1,0],[1,0,0],[0,0,0]])
    Bs=-np.diag([gb,gd,k])/2-1j*H
    v=np.sqrt(gs**2-(gb-gd)**2/16);delta=(gb-gd)/4
    tf=np.arctan2(v,delta)/v;tr=np.arctan2(v,-delta)/v
    F=expm(Bs*tf);R=expm(Bs*tr);S=R@np.diag(np.exp(-np.array([gb,gd,k])*Ts/2))@F
    assert abs(F[0,0])<1e-12 and abs(R[1,1])<1e-12
    amp=(Gr@S@Gw)[0,0]/np.sqrt(Gr[0,0].real*Gw[0,0].real)
    p=abs(amp)**2; w,V=eigh((Gw+Gw.conj().T)/2);root=(V*np.sqrt(np.maximum(w,0)))@V.conj().T
    opt=eigh(root@S.conj().T@Gr@S@root,eigvals_only=True)[-1]
    y0=np.array([1,0,0,0],complex)
    def fun(t,y):return np.r_[B@y[:3],np.abs((C@y[:3])[0])**2]
    y=solve_ivp(fun,(0,Tw),y0,rtol=1e-11,atol=1e-13).y[:,-1]
    err=abs(y[3].real-Gr[0,0].real);assert err<2e-10
    einf=kp/(k+gb)*4*g*g/(4*g*g+k*gb)
    assert abs(Gr0[0,0].real-einf)<1e-12
    cert=json.loads((HERE/'r04_certificate.json').read_text())
    assert p>=float(cert['cycle']['cycle_lower'][0]) and opt>=p-1e-12 and opt<=1+1e-12
    data=dict(eta_infinite=einf,eta_write=Gw[0,0].real,eta_read=Gr[0,0].real,matched_cycle=p,optimal_cycle=opt,entanglement_fidelity=(1+np.sqrt(p))**2/4,average_fidelity=(3+p+2*np.sqrt(p))/6,gramian_ode_error=err,swap_forward_time=tf,swap_reverse_time=tr)
    # Gaussian phase uncertainty (independent of loss), CP and fidelity test
    data['phase_noise']=[dict(sigma=s,p=p,coherence=np.sqrt(p)*np.exp(-s*s/2),average_fidelity=(3+p+2*np.sqrt(p)*np.exp(-s*s/2))/6) for s in (0,.01,.1,.5)]
    return data

if __name__=='__main__':
    rows=[film(14,d) for d in (.025,.05,.1)]
    cert=json.loads((HERE/'r04_certificate.json').read_text())
    for r,c in zip(rows,cert['film']):
        for key in ('R','T','A'):assert abs(r[key]-float(c[key][0]))<3e-13
    data=dict(environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),films=rows,film_tau_sensitivity=[film(t,.05) for t in (11,14,17)],cycle=cycle())
    (HERE/'r04_verification.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
    ds=np.linspace(.015,.15,150);rr=[film(14,d) for d in ds]
    fig,ax=plt.subplots(figsize=(6.2,3.6));ax.semilogy(ds,[r['A'] for r in rr],label='Absorption');ax.semilogy(ds,[r['T'] for r in rr],label='Transmission');ax.set_xlabel('Film thickness / vacuum wavelength');ax.set_ylabel('Power fraction');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(HERE/'r04_film.pdf');plt.close(fig)
    sig=np.linspace(0,1,150);p=data['cycle']['matched_cycle'];fig,ax=plt.subplots(figsize=(6.2,3.6));ax.plot(sig,(3+p+2*np.sqrt(p)*np.exp(-sig**2/2))/6,label='Average logical fidelity');ax.axhline(p,linestyle='--',label='Population efficiency');ax.set_xlabel('Gaussian phase standard deviation (rad)');ax.set_ylabel('Dimensionless probability / fidelity');ax.grid(alpha=.25);ax.legend();fig.tight_layout();fig.savefig(HERE/'r04_fidelity.pdf');plt.close(fig)
