#!/usr/bin/env python3
"""R7: finite-length passive 3D prismatic elastic two-guide coupler.

The analytic scattering solution is an exact full 3D elastic solution in the
invariant axial polarization of two isotropic Hooke rods (lambda=0, mu=E/2),
traction-free on their lateral surfaces. Distributed positive cross-springs
with energy K/2 integral |u1_x-u2_x|^2 dV produce the coupling. It is NOT
an embedded curved solid-torus connector, and the exact mode swap occurs at a
single designed frequency, not throughout a broadband interval.

Conventions: time dependence exp(-i omega t), propagating lead amplitude
written a exp(+ikx) + b exp(-ikx). Outputs t exp(+ikx).
"""
import cmath, json, math
from pathlib import Path
import numpy as np
ROOT = Path(__file__).resolve().parents[1]
RESULTS=ROOT/'results';FIGS=ROOT/'figures'
RESULTS.mkdir(exist_ok=True);FIGS.mkdir(exist_ok=True)

def amplitudes(omega, E=1., rho=1., L=1., K=None):
    if K is None:K=3*math.pi**2*E/(2*L**2)
    if omega<=0 or E<=0 or rho<=0 or L<=0 or K<0:
        raise ValueError('Frequency, stiffness, density, length must be positive; K nonnegative')
    k=omega*math.sqrt(rho/E)
    beta=cmath.sqrt(k*k-2*K/E)
    if abs(beta)<1e-12:
        # Continuous threshold limit of sin(beta L)/beta
        c=1+0j;sb=L+0j; b_sin=0+0j
        D=c-0.5j*k*sb
        r= (-2*K/E)*sb/(2j*k*D)
    else:
        c=cmath.cos(beta*L)
        sn=cmath.sin(beta*L)
        D=c-1j*(k*k+beta*beta)/(2*k*beta)*sn
        r=1j*(beta*beta-k*k)/(2*k*beta)*sn/D
    t=cmath.exp(-1j*k*L)/D
    tmat=np.array([[.5*(1+t),.5*(1-t)],[.5*(1-t),.5*(1+t)]],dtype=complex)
    rmat=np.array([[.5*r,-.5*r],[-.5*r,.5*r]],dtype=complex)
    swap=abs(tmat[1,0])**2
    same=abs(tmat[0,0])**2
    reflected=float(np.linalg.norm(rmat[:,0])**2)
    transmitted=float(np.linalg.norm(tmat[:,0])**2)
    return dict(omega=omega, E=E,rho=rho,L=L,K=K,k=k,beta=beta,
        tminus=t,rminus=r,transmission=tmat,reflection=rmat,
        swapped=swap,same=same,reflected=reflected,transmitted=transmitted,
        flux_defect=abs(transmitted+reflected-1.),
        unitary_defect=float(np.max(np.abs(tmat.conj().T@tmat+rmat.conj().T@rmat-np.eye(2)))))

def exact_profile(x, E=1.,rho=1.,L=1.):
    """Exact u1,u2 for unit incoming channel 1 at omega=2 pi c/L.
    Values outside the coupler are continued with free propagating leads.
    """
    w=2*math.pi*math.sqrt(E/rho)/L
    k=w*math.sqrt(rho/E)
    if x<0:return (cmath.exp(1j*k*x),0j)
    if x>L:return (0j,cmath.exp(1j*k*x))
    up=cmath.exp(1j*2*math.pi*x/L)
    um=math.cos(math.pi*x/L)+2j*math.sin(math.pi*x/L)
    return .5*(up+um),.5*(up-um)

def build_results(make_fig=True):
    E=rho=L=1.
    omega0=2*math.pi;K0=3*math.pi**2/2
    design=amplitudes(omega0,E,rho,L,K0)
    assert design['swapped']>=1-1e-12
    assert design['reflected']<1e-25
    assert abs(design['transmission'][0,1]-1)<1e-12
    rng=np.random.default_rng(20261111)
    max_balance=0.
    for _ in range(200):
        omega=float(rng.uniform(.87,1.4)*omega0)
        K=K0*float(rng.uniform(.8,1.2))
        a=amplitudes(omega,K=K)
        max_balance=max(max_balance,a['flux_defect'],a['unitary_defect'])
        assert a['flux_defect']<1e-11
    samples=[]
    for rel in [-.0001,-.00005,0.,.00005,.0001]:
        d=amplitudes(omega0,K=K0*(1+rel))
        samples.append({'rel_K':rel,'swap_efficiency':d['swapped'],
             'transmitted_total':d['transmitted'],'reflected_total':d['reflected'],
             'same_channel':d['same']})
    out={'model':'two 3D isotropic straight elastic prisms, exact axial invariant subspace, finite positive spring cross-coupler',
         'not_covered':'embedded curved solid torus real connector, arbitrary elastic modes, measured loss',
         'design':{'E_Pa':1.,'rho_kg_m3':1.,'length_m':1.,'omega_rad_s':omega0,
                   'K_N_m4':K0,'kL':2*math.pi,'betaL':math.pi,
                   'transfer_matrix':[[0,1],[1,0]],'reflection_matrix':[[0,0],[0,0]],
                   'numerical_swap_efficiency':design['swapped'],'numerical_reflection':design['reflected']},
         'physical_example':{'E_Pa':1e9,'rho_kg_m3':1000.,'length_m':.1,
            'f_Hz':10000.,'K_N_m4':3*math.pi**2*1e9/(2*.1**2)},
         'fixed_frequency_K_variations':samples,'max_flux_defect_random_cases':max_balance,
         'notes':'Numerical outputs check a separate exact theorem; no experimentally measured efficiency.'}
    (RESULTS/'r7_finite_connector.json').write_text(json.dumps(out,indent=2))
    if make_fig:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        ratios=np.linspace(.88,1.20,700)
        rows=[amplitudes(float(a*omega0),K=K0) for a in ratios]
        fig,ax=plt.subplots(figsize=(7.0,3.75))
        ax.plot(ratios,[r['swapped'] for r in rows],label='Swapped output channel')
        ax.plot(ratios,[r['same'] for r in rows],label='Unswapped output channel')
        ax.plot(ratios,[r['reflected'] for r in rows],label='Total reflection')
        ax.axvline(1.,ls=':',c='0.35',lw=1)
        ax.set(xlabel=r'Frequency $\omega/\omega_0$',ylabel='Power fraction',ylim=(-.02,1.03))
        ax.grid(alpha=.23);ax.legend(fontsize=8,loc='best')
        fig.tight_layout();fig.savefig(FIGS/'fig13_r7_finite_swap.pdf');plt.close(fig)
    return out

if __name__=='__main__':
    print(json.dumps(build_results(),indent=2))
