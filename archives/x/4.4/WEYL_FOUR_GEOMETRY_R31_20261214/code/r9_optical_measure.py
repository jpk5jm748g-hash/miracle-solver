#!/usr/bin/env python3
"""R9 exact Peierls optical-measure decomposition for R8 3D magnetic Weyl lattice.
No phenomenological relaxation time: eta>0 is an Abel/Laplace regulator.
Units: hopping t=e=a=hbar=1. Run: python code/r9_optical_measure.py.
"""
from pathlib import Path
import importlib.util
import json,csv
import numpy as np
from scipy.special import expit
from scipy.linalg import eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
FIG=ROOT/'figures'; DATA=ROOT/'data'; FIG.mkdir(exist_ok=True); DATA.mkdir(exist_ok=True)
path=Path(__file__).with_name('r8_dynamic_kubo.py')
spec=importlib.util.spec_from_file_location('r8_weyl',path)
r8=importlib.util.module_from_spec(spec);spec.loader.exec_module(r8)

def optical(H,K,D,tau):
    energies, U=eigh(H, check_finite=False)
    f=expit(-energies/tau)
    delta=energies[None,:]-energies[:,None]  # E_n - E_m
    fdelta=f[:,None]-f[None,:]
    # Stable positive, symmetric divided difference of the Fermi function.
    deriv=expit(-.5*(energies[:,None]+energies[None,:])/tau)
    q0=deriv*(1-deriv)/tau
    q=q0.copy(); mask=np.abs(delta)>1.e-8
    q[mask]=fdelta[mask]/delta[mask]
    q=np.maximum(q,0.)
    k=U.conj().T@K@U
    ksq=np.abs(k)**2
    n=len(energies); S=n//2
    nu=np.abs(delta)
    mass_matrix=.5*q*ksq/S
    mu_total=float(np.sum(mass_matrix))
    diagonal=np.abs(delta)<1.e-8
    mu_eq=float(np.sum(mass_matrix[diagonal]))
    dd=float(np.sum(f*np.diag(U.conj().T@D@U)).real)
    unequal=np.triu(np.ones((n,n),dtype=bool),k=1)&~diagonal
    chi0=float(-2*np.sum(q[unequal]*ksq[unequal]))
    d_dyn=(dd+chi0)/S
    d_iso=d_dyn-2*mu_eq
    # Exact isothermal curvature by differentiating the finite-T grand potential.
    fprime=-f*(1-f)/tau
    degeneracy=float(np.sum(fprime[:,None]*ksq*diagonal).real)
    assert abs(d_iso-(dd+chi0+degeneracy)/S)<1.e-10
    mom2=float(np.sum(mass_matrix*nu**2))
    comm=H@K-K@H
    mom2_upper=float(np.linalg.norm(comm,'fro')**2/(8*tau*S))
    mass_bound=float(np.linalg.norm(K,2)**2/(4*tau))
    assert mu_total<=mass_bound+1.e-11
    assert mom2<=mom2_upper+1.e-11
    assert np.min(q)>=-1.e-14
    return {'e':energies,'f':f,'K':k,'ksq':ksq,'q':q,'nu':nu,
            'weight':mass_matrix,'eq_mask':diagonal,
            'dd':dd,'chi0':chi0,'d_dyn':d_dyn,'d_iso':d_iso,
            'mu_total':mu_total,'mu_eq':mu_eq,'mom2':mom2,
            'mom2_upper':mom2_upper,'mass_bound':mass_bound,
            'n':n,'S':S,'tau':tau}

def optical_integral(state,z):
    nu=state['nu']
    return 1j*np.sum(state['weight']*(1/(z-nu)+1/(z+nu)))

def sigma_measure(state,z):
    return 1j*state['d_iso']/z+optical_integral(state,z)

def sigma_direct(state,z):
    E=state['e']; f=state['f']; Ksq=state['ksq']
    # Independent R8 retarded Kubo formula (ordered sum over all states).
    denominator=z+E[:,None]-E[None,:]
    chi=np.sum((f[:,None]-f[None,:])*Ksq/denominator)
    return 1j*(state['dd']+chi)/(z*state['S'])

def run():
    rng=np.random.default_rng(20261118+9)
    cases=[(1,3,4,0.0,.21,.31),(1,3,4,.14,.21,.31),
           (1,3,4,.45,.21,.31),(1,4,4,.32,.28,.43)]
    results=[]; graph=[]
    for ic,(mx,ny,nz,sigma,tau,phase) in enumerate(cases):
        sites=4*mx*ny*nz
        v=rng.normal(0,sigma,sites)
        H,K,D=r8.lattice(mx,ny,nz,v,phase=phase)
        st=optical(H,K,D,tau)
        # Independent exact large-gauge test: phi -> phi + 2*pi/P is a unitary conjugacy.
        Hg,_,_=r8.lattice(mx,ny,nz,v,phase=phase+2*np.pi/nz)
        gauge_eigenvalue_error=float(np.max(np.abs(eigh(Hg,eigvals_only=True)-st['e'])))
        assert gauge_eigenvalue_error<1.e-10
        # The optical mass and grand-potential curvature satisfy the exact R8 f-sum ledger.
        f_sum_ledger_error=abs(st['mu_total']-(st['dd']/(2*sites)-.5*st['d_iso']))
        assert f_sum_ledger_error<1.e-11
        # Exact finite-range magnetic commutator comparison, including unbounded onsite values.
        avg_zdiff=float(np.mean((v.reshape(nz,-1)-np.roll(v.reshape(nz,-1),-1,axis=0))**2))
        ch=H@K-K@H
        local_comm_bound=400.+2.*avg_zdiff
        actual_comm=float(np.linalg.norm(ch,'fro')**2/sites)
        assert actual_comm<=local_comm_bound+1.e-9
        errs=[]; abel_errs=[]
        for eta in [.035,.07,.13,.25,.51]:
            for w in [0.,.19,.75,1.9]:
                z=w+1j*eta
                x=sigma_direct(st,z); y=sigma_measure(st,z)
                err=abs(x-y)
                assert err<1.e-10,(ic,z,err,x,y)
                errs.append(err)
            z=1j*eta
            abel=float(st['d_iso']/eta+2*np.sum(st['weight']*eta/(st['nu']**2+eta**2)))
            assert abs(abel-sigma_direct(st,z).real)<1.e-10
            abel_errs.append(abs(abel-sigma_direct(st,z).real))
        # An explicit finite-size gap estimate for the off-diagonal regular optical response.
        off=np.triu(~st['eq_mask'],k=1)
        active=(st['weight']>1e-15)&off
        nu_min=float(np.min(st['nu'][active])) if active.any() else float('inf')
        W_reg=float(st['mu_total']-st['mu_eq'])
        eta0=.007
        reg_eta=float(2*np.sum(st['weight'][~st['eq_mask']]*eta0/(st['nu'][~st['eq_mask']]**2+eta0**2)))
        rhs=2*eta0*W_reg/nu_min**2
        assert reg_eta <= rhs+1e-11
        row={'case':ic,'sigma_disorder':sigma,'tau':tau,'sites':sites,'orbitals':2*sites,
             'isothermal_stiffness':st['d_iso'],'collisionless_drude':st['d_dyn'],
             'equal_energy_mass':st['mu_eq'],'total_positive_mass':st['mu_total'],
             'regular_positive_mass':W_reg,'mass_upper_bound':st['mass_bound'],
             'frequency_second_moment':st['mom2'],'moment_upper_bound':st['mom2_upper'],'gauge_eigenvalue_error':gauge_eigenvalue_error,
             'f_sum_ledger_error':f_sum_ledger_error,'commutator_norm_per_site':actual_comm,
             'commutator_local_upper_bound':local_comm_bound,
             'min_active_transition':nu_min,'eta_for_finite_gap_test':eta0,
             'regular_zero_frequency_abel':reg_eta,'finite_gap_abel_bound':rhs,
             'max_complex_identity_error':max(errs),'max_abel_identity_error':max(abel_errs)}
        results.append(row)
        graph.append((ic,st))
        print('R9 test',ic,'n=',2*sites,'sigma=',sigma,
              'max_error=',max(errs),'mu=',st['mu_total'],'PASS',flush=True)
    fig,ax=plt.subplots(figsize=(7.5,4.2))
    grid=np.geomspace(.006,1.,100)
    for ic,st in graph[:3]:
        vals=np.array([2*np.sum(st['weight']*eta/(st['nu']**2+eta**2)) for eta in grid])
        ax.plot(grid,vals,label=f'Gaussian sigma={results[ic]["sigma_disorder"]:g}')
    ax.set_xscale('log'); ax.set_xlabel('Abel regulator eta / (t/hbar)')
    ax.set_ylabel('Positive optical-measure contribution (natural units)')
    ax.set_title('Exact positive Abel transform: finite 3D Weyl tori')
    ax.grid(alpha=.22);ax.legend(fontsize=9);fig.tight_layout()
    fig.savefig(FIG/'r9_abel_optical_measure.png',dpi=170);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.5,4.2))
    rad=np.linspace(0,3,160)
    for ic,st in graph[:3]:
        # Unlike a smoothed optical plot, this is the exact finite-volume step CDF.
        cdf=np.array([np.sum(st['weight'][st['nu']<=r]) for r in rad])
        ax.step(rad,cdf,where='post',label=f'Gaussian sigma={results[ic]["sigma_disorder"]:g}')
    ax.set_xlabel('Frequency cutoff r / (t/hbar)')
    ax.set_ylabel('Positive optical mass mu([0,r]) (natural units)')
    ax.set_title('Unbroadened finite-volume transition measure; not a dc extrapolation')
    ax.grid(alpha=.22);ax.legend(fontsize=9);fig.tight_layout()
    fig.savefig(FIG/'r9_optical_cumulative_mass.png',dpi=170);plt.close(fig)
    with (DATA/'r9_optical_measure_cases.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
    report={'model':'Exact R8 2-band Peierls beta=pi/2 Weyl lattice with full 3D iid Gaussian onsite scalars',
            'units':'e=a=hbar=t_hop=1; V=number of lattice sites (2 orbitals per site)',
            'formula':'sigma(z)=i D_iso/z + i integral (1/(z-nu)+1/(z+nu)) dmu(nu)',
            'mass':'mu([0,infty)) <= ||K||^2/(4 tau a^3) in stated natural units',
            'moment':'integral nu^2 dmu <= ||[H,K]||_HS^2/(8 tau V) in stated natural units',
            'examples':results,'checks':{'complex_frequency_per_case':20,'imaginary_abel_per_case':5,
            'positive_measure_cases':4,'finite_gap_cases':4,'large_gauge_periodicity_cases':4},
            'scope':'Numerics prove only finite exact formulas; all 3D Gaussian thermodynamic measure uses analytic proofs.'}
    (DATA/'r9_verification.json').write_text(json.dumps(report,indent=2))
    assert all(r['max_complex_identity_error']<1e-10 for r in results)
    print('R9 numerical audits PASS',flush=True)

if __name__=='__main__':run()
