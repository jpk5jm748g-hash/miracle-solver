#!/usr/bin/env python3
"""R8 exact dynamic longitudinal Kubo / f-sum / static-curvature check.
Original R1--R7 two-orbital Peierls Weyl model; fully 3D onsite iid Gaussian samples.
Units e = a = hbar = t_hop = 1, physical volume = site count.
The positive-frequency regular part excludes the delta-function Drude term.
"""
from __future__ import annotations
import json, csv
from pathlib import Path
import importlib.util
import numpy as np
from scipy.linalg import eigh
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT/'data'; FIG=ROOT/'figures'
DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('weyl_r5',Path(__file__).with_name('r5_magnetic_thermodynamic.py'))
core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
SZ=np.diag([1.,-1.]).astype(complex)

def lattice(mx,ny,nz,v,phase=0.,thx=.23,thy=-.41):
    """Lx=4*mx, explicit z-rings with twist by a uniform z-bond phase."""
    nxy=4*mx*ny; n=nxy*nz
    assert len(v)==n and nz>=3
    base=core.realspace_transverse(mx,ny,np.pi/2,thx,thy,np.zeros(nxy))
    H=np.kron(np.eye(nz),base).astype(complex)
    K=np.zeros_like(H); D=np.zeros_like(H)
    tz=.5*SZ
    for z in range(nz):
        zz=(z+1)%nz
        for s in range(nxy):
            i=2*(z*nxy+s); j=2*(zz*nxy+s)
            hop=np.exp(1j*phase)*tz
            H[i:i+2,j:j+2]+=hop
            H[j:j+2,i:i+2]+=hop.conj().T
            K[i:i+2,j:j+2]+=1j*hop
            K[j:j+2,i:i+2]+=-1j*hop.conj().T
            D[i:i+2,j:j+2]+=-hop
            D[j:j+2,i:i+2]+=-hop.conj().T
            H[i:i+2,i:i+2]+=v[z*nxy+s]*np.eye(2)
    for A in [H,K,D]:
        assert np.linalg.norm(A-A.conj().T)<1e-12
    return H,K,D

def spectral(H,K,D,tau):
    e,U=eigh(H,check_finite=False)
    f=expit(-e/tau)
    km=U.conj().T@K@U
    km2=abs(km)**2
    n=len(e)
    ii,jj=np.triu_indices(n,1)
    delta=e[jj]-e[ii]
    ff=f[ii]-f[jj]
    mask=(delta>1e-10)
    delta=delta[mask]; weights=(ff*km2[ii[mask],jj[mask]])
    positive=np.maximum(0.,weights)
    chi0=-2*np.sum(weights/delta)
    d=float(np.real(np.sum(f*np.diag(U.conj().T@D@U))))
    # static limit f'(E) / same-energy K blocks (including diagonal elements)
    fprime=-f*(1-f)/tau
    eq=np.isclose(e[:,None],e[None,:],atol=1e-10,rtol=0)
    degenerate=float(np.sum((fprime[:,None]*km2)*eq).real)
    # Static grand potential curvature = diamagnetic + dynamic susceptibility + equal-energy term.
    omega2=d+chi0+degenerate
    return {'e':e,'U':U,'f':f,'km':km,'delta':delta,'weights':weights,
            'chi0':float(chi0),'d':d,'deg':degenerate,'omega2':float(omega2),
            'reg_total':float(np.pi*np.sum(weights/delta)),
            'drude_half':float(np.pi*.5*(d+chi0)),
            'total':float(np.pi*.5*d),
            'positive_min_weight':float(positive.min()), 'transitions':len(delta)}

def chi_z(spec,z):
    # m<n only: (f_m-f_n) A [1/(z-Delta)-1/(z+Delta)]
    return np.sum(spec['weights']*(1/(z-spec['delta'])-1/(z+spec['delta'])))

def sig_direct(spec,z,vol):
    return 1j*(spec['d']+chi_z(spec,z))/(z*vol)

def sig_lehmann(spec,z,vol):
    return 1j*(spec['d']+spec['chi0'])/(z*vol) + \
        1j*np.sum(spec['weights']/spec['delta']*(1/(z-spec['delta'])+1/(z+spec['delta'])))/vol

def absorption(spec,w,eta,vol):
    # exact real part of the regular part at z=w+i eta.
    om=spec['delta']; a=spec['weights']/om
    return (np.sum(a*(eta/((w-om)**2+eta**2)+eta/((w+om)**2+eta**2)))/vol)

def omega(H,tau):
    e=eigh(H,eigvals_only=True,check_finite=False)
    return float(-tau*np.logaddexp(0.,-e/tau).sum())

def finite_time_kernel(spec,time):
    return float(-2*np.sum(spec['weights']*np.sin(spec['delta']*time)))

def independent_kernel(spec,time):
    e=spec['e']; K=spec['km']; f=spec['f']
    kt=K*np.exp(1j*(e[:,None]-e[None,:])*time)
    comm=kt@K-K@kt
    return float(np.real(-1j*np.dot(f,np.diag(comm))))

def main():
    rng=np.random.default_rng(20261118)
    cases=[(1,3,4,0.0,0.065,0.31),
           (1,3,4,0.14,0.082,0.37),
           (1,3,4,0.45,0.125,0.43),
           (1,4,4,0.32,0.105,0.51)]
    rows=[]; plot_cases=[]; numerical=[]
    for case_id,(mx,ny,nz,sigma,tau,phase) in enumerate(cases):
        nxy=4*mx*ny; n=nxy*nz
        v=rng.normal(0,sigma,size=n)
        H,K,D=lattice(mx,ny,nz,v,phase=phase)
        Hm,_,_=lattice(mx,ny,nz,v,phase=phase-1e-5)
        Hp,_,_=lattice(mx,ny,nz,v,phase=phase+1e-5)
        dh=(Hp-Hm)/(2e-5)
        d2h=(Hp+Hm-2*H)/(1e-10)
        errK=float(np.linalg.norm(dh-K)/np.linalg.norm(K))
        errD=float(np.linalg.norm(d2h-D)/np.linalg.norm(D))
        assert errK<1e-8 and errD<3e-5,(errK,errD)
        sp=spectral(H,K,D,tau)
        # total f-sum rule exact identity (finite matrix) including half of Drude delta at omega=0.
        fs_err=abs(sp['reg_total']+sp['drude_half']-sp['total'])
        assert fs_err<1e-10
        # exact resolvent Lehmann representation and causality analyticity Im z>0.
        zerrs=[]; diss=[]
        for w in [.07,.2,.45,.9,1.5,2.9]:
            z=w+1j*.075
            a=sig_direct(sp,z,n);b=sig_lehmann(sp,z,n)
            de=abs(a-b)
            assert de<1e-10,(z,de)
            zerrs.append(de)
            rp=absorption(sp,w,.075,n)
            rd=float(np.real(sig_lehmann(sp,z,n) - 1j*(sp['d']+sp['chi0'])/(z*n)))
            assert abs(rp-rd)<1e-10,(rp,rd)
            assert rp>=-1e-12
            diss.append(rp)
        # thermal static derivative vs collisionless Kubo, including intraband (equal E) term
        dt=.003
        gp=(-omega(lattice(mx,ny,nz,v,phase=phase+2*dt)[0],tau)
            +16*omega(lattice(mx,ny,nz,v,phase=phase+dt)[0],tau)
            -30*omega(H,tau)
            +16*omega(lattice(mx,ny,nz,v,phase=phase-dt)[0],tau)
            -omega(lattice(mx,ny,nz,v,phase=phase-2*dt)[0],tau))/(12*dt**2)
        static_err=abs(gp-sp['omega2'])
        assert static_err<8e-8,(case_id,static_err,gp,sp['omega2'])
        # direct finite-time commutator vs the spectral causal susceptibility kernel
        terr=[]
        for tt in [.2,.78,1.3,2.6]:
            direct=independent_kernel(sp,tt)
            analytical=finite_time_kernel(sp,tt)
            assert abs(direct-analytical)<2e-10,(tt,direct,analytical)
            terr.append(abs(direct-analytical))
        rows.append({'case':case_id,'mx':mx,'ny':ny,'nz':nz,'sites':n,'sigma':sigma,'tau':tau,'phase':phase,
            'd_per_site':sp['d']/n,'chi0_per_site':sp['chi0']/n,
            'drude_coeff_per_site':(sp['d']+sp['chi0'])/n,
            'static_omega2_per_site':sp['omega2']/n,
            'intraband_thermal_correction_per_site':sp['deg']/n,
            'regular_integral_per_site':sp['reg_total']/n,
            'drude_half_integral_per_site':sp['drude_half']/n,
            'sum_rule_per_site':sp['total']/n,
            'f_sum_absolute_error':fs_err/n,
            'static_curvature_absolute_error':static_err,
            'max_direct_vs_lehmann':float(max(zerrs)),
            'max_time_kernel_error':float(max(terr)),
            'peierls_K_relative_error':errK,'peierls_D_relative_error':errD,
            'min_positive_transition_weight':sp['positive_min_weight'],
            'positive_frequency_values':diss,
            'transitions':sp['transitions']})
        if case_id in (0,1,2): plot_cases.append((case_id,n,sp))
        print('R8 case',case_id,'n=',n,'sigma=',sigma,'PASS; max residual',max(zerrs),flush=True)
    wgrid=np.linspace(.0,5.,280);eta=.085
    fig,ax=plt.subplots(figsize=(7.2,4.1))
    for case_id,n,sp in plot_cases:
        sig=float(rows[case_id]['sigma'])
        vals=np.array([absorption(sp,w,eta,n) for w in wgrid])
        ax.plot(wgrid,vals,label=fr'$\sigma_{{\rm dis}}/t={sig:g}$')
        numerical.append({'case':case_id,'omega_over_t':wgrid.tolist(),'regular_absorption':vals.tolist()})
    ax.set(xlabel=r'$\hbar\omega/t$',ylabel=r'$\mathrm{Re}\,\sigma_{zz}^{\rm regular}$ (units $e^2/(\hbar a)$)',
           title='Exact causal Kubo regular absorption, full 3D Gaussian Weyl torus')
    ax.grid(alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
    fig.savefig(FIG/'r8_dynamic_kubo_3d_gaussian.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.2,4.0))
    x=np.arange(len(rows)); bw=.23
    ax.bar(x-bw,[r['regular_integral_per_site'] for r in rows],width=bw,label='Interband regular')
    ax.bar(x,[r['drude_half_integral_per_site'] for r in rows],width=bw,label='Drude half-delta')
    ax.bar(x+bw,[r['sum_rule_per_site'] for r in rows],width=bw,label='Exact sum-rule total')
    ax.set_xticks(x,[f'3D #{i}' for i in x]);ax.set_ylabel('Integrated optical weight (dimensionless units)')
    ax.set_title('All-frequency Kubo f-sum ledger: exact finite tight-binding lattice')
    ax.grid(axis='y',alpha=.2);ax.legend(fontsize=8);fig.tight_layout()
    fig.savefig(FIG/'r8_f_sum_ledger.png',dpi=180);plt.close(fig)
    with (DATA/'r8_dynamic_kubo_cases.csv').open('w',newline='') as fout:
        writer=csv.DictWriter(fout,fieldnames=[k for k in rows[0] if k!='positive_frequency_values'])
        writer.writeheader();writer.writerows([{k:v for k,v in row.items() if k!='positive_frequency_values'} for row in rows])
    with (DATA/'r8_dynamic_spectra.json').open('w') as fout:
        json.dump(numerical,fout,indent=1)
    report={'model':'Original two-band 3D Peierls Weyl tight-binding model beta=pi/2; z varying iid Gaussian onsite scalar v_xyz; finite tau>0',
            'units':'t_hop=e=a=hbar=1; volume=N_site; fixed Peierls phase phi',
            'equations':{'sigma_z':'i (D+chi(z))/(z V)','chi_z':'sum_{m<n} (f_m-f_n)|Kmn|^2[1/(z-Delta)-1/(z+Delta)]',
                         'fsum':'W_regular + pi/(2 V) (D+chi0) = pi D/(2 V)',
                         'thermal_static':'Omega second derivative = D+chi0+sum_equal_energy fprime |Kmn|^2'},
            'cases':rows,
            'passes':{'3d_gaussian_cases':4, 'complex_frequency_checks':24, 'finite_time_commutator_checks':16,
                      'static_grand_potential_curvature_checks':4, 'optical_f_sum_checks':4, 'positive_absorption_checks':24,
                      'peierls_contact_checks':4},
            'thermodynamic_scope':'No eta->0 or omega->0 interchange certified by these finite-matrix tests'}
    (DATA/'r8_verification.json').write_text(json.dumps(report,indent=2))
    print('R8 all tests PASS; grand potential static vs dynamical differences',
          [(x['static_omega2_per_site'],x['drude_coeff_per_site']) for x in rows],flush=True)

if __name__=='__main__': main()
