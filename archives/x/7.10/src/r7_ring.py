#!/usr/bin/env python3
"""R7 exact monodromy of a *one-dimensional* closed two-channel toroidal loop.
The finite spring segment gives a dynamical parity-selective phase, not an
intrinsic geometric Moebius bundle.  No curved-3D-elastic reduction is claimed.
"""
import json,math
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results';RESULTS.mkdir(exist_ok=True)

def propagation(q,l):
    return np.array([[math.cos(q*l), math.sin(q*l)/q],[-q*math.sin(q*l),math.cos(q*l)]])

def transfer(omega, E=1.,rho=1.,L=1.,C=1.5,K=None):
    if K is None:K=3*math.pi**2*E/(2*L**2)
    k=omega*math.sqrt(rho/E); beta=np.sqrt(complex(k*k-2*K/E))
    # for complex beta use numpy trig rather than math
    M_b=np.array([[np.cos(beta*L),np.sin(beta*L)/beta],[-beta*np.sin(beta*L),np.cos(beta*L)]],dtype=complex)
    M_o=propagation(k,C-L)
    Mminus=M_o @ M_b
    Mplus=propagation(k,C)
    return Mplus,Mminus

def fourier_odd(M=20,E=1.,rho=1.,L=1.,C=1.5,K=None):
    if K is None:K=3*math.pi**2*E/(2*L**2)
    ns=np.arange(-M,M+1);n=len(ns)
    kmodes=2*math.pi*ns/C
    H=np.diag((E/rho)*kmodes**2).astype(complex)
    for a in range(n):
        for b in range(n):
            d=int(ns[b]-ns[a])
            if d==0:I=L/C
            else:I=np.expm1(2j*math.pi*d*L/C)/(2j*math.pi*d)
            H[a,b]+=2*K/rho*I
    assert np.max(abs(H-H.conj().T))<1e-11
    vals=np.linalg.eigvalsh(H)
    w=4*math.pi**2*E/(rho*L**2)
    closest=vals[np.argsort(abs(vals-w))[:2]]
    return [float(x) for x in sorted(closest)]

def build_results():
    E=rho=L=1.;C=1.5;K=1.5*math.pi**2;omega0=2*math.pi
    plus,minus=transfer(omega0,E,rho,L,C,K)
    assert np.max(abs(plus+np.eye(2)))<2e-14
    assert np.max(abs(minus-np.eye(2)))<2e-14
    design_square=omega0**2
    gap=(20/9)*math.pi**2*E/(rho*L**2)
    out={'model':'periodic two-channel 1D closed ring, C=3L/2; finite distributed cross-springs',
         'note':'resonant dynamical exchange emulates Z2 phase at this omega; not geometric Moebius seam',
         'design_eigenvalue_omega_squared':design_square,
         'odd_monodromy_equals_I':True,'even_monodromy_equals_minus_I':True,
         'exact_even_sector_spectral_distance':gap,
         'exact_even_spectral_distance_over_pi_squared':'20/9 * E/(rho*L^2)',
         'K_relative_tolerance':.0001,
         'odd_eigenvalue_shift_bound':3e-4*math.pi**2,
         'parity_separation_lower':gap-3e-4*math.pi**2,
         'odd_Fourier_Galerkin':{str(M):fourier_odd(M,E,rho,L,C,K) for M in [8,16,32,64]},
         'scope':'Monodromy is exact, Galerkin eigensolves are floating numerical checks.'}
    (RESULTS/'r7_closed_ring.json').write_text(json.dumps(out,indent=2))
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ns=[8,16,32,64]
    detunings=[[abs(v-design_square) for v in out['odd_Fourier_Galerkin'][str(m)]] for m in ns]
    fig,ax=plt.subplots(figsize=(6.8,3.55))
    ax.loglog(ns,[p[0] for p in detunings],marker='o',label='First odd mode |FEM-like Galerkin - exact|')
    ax.loglog(ns,[p[1] for p in detunings],marker='s',label='Second odd mode |Galerkin - exact|')
    ax.set(xlabel='Truncation M (Fourier indices from -M to M)',ylabel=r'Squared-frequency detuning $|\omega_h^2-\omega_0^2|$')
    ax.grid(alpha=.23);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(ROOT/'figures'/'fig15_r7_ring_galerkin.pdf');plt.close(fig)
    return out

if __name__=='__main__':print(json.dumps(build_results(),indent=2))
