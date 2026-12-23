#!/usr/bin/env python3
"""R7 reproduction of finite-temperature regularized magnetic Weyl spectral flow.

Uses the original real-space Peierls Hamiltonian from R5 with no redefinition.
Finite-size tests are diagnostics; thermodynamic/Wegner theorems are analytic.
"""
from __future__ import annotations
import csv, json, math
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh, eigh
from scipy.special import expit
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import importlib.util

ROOT = Path(__file__).resolve().parent.parent
DATA=ROOT/'data'; FIG=ROOT/'figures'
DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('r5_source', Path(__file__).with_name('r5_magnetic_thermodynamic.py'))
core=importlib.util.module_from_spec(spec); spec.loader.exec_module(core)
SZ=np.diag([1.,-1.]).astype(complex)

def fermi(es,tau):
    return expit(-np.asarray(es)/tau)

def thermflow(M,N,v,tau,thx=0.,thy=0.):
    E0=eigvalsh(core.realspace_transverse(M,N,0.,thx,thy,v),check_finite=False)
    Ep=eigvalsh(core.realspace_transverse(M,N,np.pi,thx,thy,v),check_finite=False)
    return float(np.sum(fermi(E0,tau))-np.sum(fermi(Ep,tau)))

def zeroflow(M,N,v,thx=0.,thy=0.):
    E0=eigvalsh(core.realspace_transverse(M,N,0.,thx,thy,v),check_finite=False)
    Ep=eigvalsh(core.realspace_transverse(M,N,np.pi,thx,thy,v),check_finite=False)
    return int((E0<0).sum()-(Ep<0).sum())

def stat_derivative(M,N,v,q,tau,thx=0.,thy=0.):
    H=core.realspace_transverse(M,N,q,thx,thy,v)
    e,u=eigh(H,check_finite=False)
    dz=np.kron(np.eye(4*M*N), -math.sin(q)*SZ)
    expectation=np.real(np.sum(u.conj()*(dz@u),axis=0))
    fx=fermi(e,tau)
    return float(np.dot(-fx*(1-fx)/tau,expectation))

def main():
    rng=np.random.default_rng(20261117+7)
    one_site=[]; envelopes=[]
    for M,N in [(1,3),(1,4),(2,3)]:
        S=4*M*N
        for k in range(12):
            v=rng.normal(0.,(.03,.4,4.)[k%3],S)
            site=int(rng.integers(S))
            z=float(rng.choice([-1,1])*rng.uniform(.1,150))
            v2=v.copy();v2[site]=z
            tx,ty=float(rng.uniform(-math.pi,math.pi)),float(rng.uniform(-math.pi,math.pi))
            tau=(.008,.04,.2,1.)[k%4]
            x=thermflow(M,N,v,tau,tx,ty)
            y=thermflow(M,N,v2,tau,tx,ty)
            assert abs(x-y)<=2+1e-9, (M,N,k,x,y)
            one_site.append({'M':M,'N':N,'tau':tau,'original_I':x,'replacement_I':y,'abs_change':abs(y-x)})
    print('R7 rank-two site finite-temperature bound PASS 36 cases',flush=True)
    comparison=[]
    b=.50*core.GAMMA;R=5.5
    for M,N in [(1,3),(2,3)]:
        S=4*M*N
        for sigma in [.006,.03,.3,3,30]:
            v=rng.normal(0.,sigma,S)
            vclip=np.clip(v,-b,b)
            vstrong=v.copy();vstrong[np.abs(v)<=R]=R
            ka=int(np.sum(np.abs(v)>b)); kb=int(np.sum(np.abs(v)<=R))
            for tau in [.004,.025,.13]:
                xf=thermflow(M,N,v,tau)
                xclip=thermflow(M,N,vclip,tau)
                xstrong=thermflow(M,N,vstrong,tau)
                assert abs(xf-xclip)<=2*ka+1e-9
                assert abs(xf-xstrong)<=2*kb+1e-9
                weak=2*ka/(M*N)+16*math.exp(-(core.GAMMA-b)/tau)
                strong=2*kb/(M*N)+16*math.exp(-(R-5.)/tau)
                assert abs(xf/(M*N)-1)<=weak+1e-8,('weak envelope',M,N,sigma,tau,xf/(M*N),weak)
                assert abs(xf/(M*N))<=strong+1e-8,('strong envelope',M,N,sigma,tau,xf/(M*N),strong)
                assert abs(xf/(M*N))<=4/tau+1e-8
                comparison.append({'M':M,'N':N,'sigma':sigma,'tau':tau,'flow_per_flux':xf/(M*N),
                    'rare_large_sites':ka,'rare_small_sites':kb,'weak_cap':weak,'strong_cap':strong})
    print('R7 both finite-T rare-site comparators and high-T bound PASS',len(comparison),'cases',flush=True)

    # Independent finite-difference check of exact equilibrium response derivative.
    derivative=[]
    for M,N in [(1,3),(1,4)]:
        v=rng.normal(0,.21,4*M*N)
        tx,ty=.23,-.71
        for q,tau in [(0.34,.07),(1.2,.16),(2.3,.04)]:
            h=2e-5
            d=(sum(fermi(eigvalsh(core.realspace_transverse(M,N,q+h,tx,ty,v)),tau))-
               sum(fermi(eigvalsh(core.realspace_transverse(M,N,q-h,tx,ty,v)),tau)))/(2*h)
            ex=stat_derivative(M,N,v,q,tau,tx,ty)
            assert abs(d-ex)<5e-7,('derivative',d,ex,M,N,q)
            derivative.append({'M':M,'N':N,'q':q,'tau':tau,'finite_diff':float(d),'analytic_trace':ex,'abs_error':abs(d-ex)})
    print('R7 exact static response derivative PASS',len(derivative),'cases',flush=True)
    # Integrate the static response over kz and compare against the endpoint trace.
    v=rng.normal(0,.09,12)
    tau=.063;M=1;N=3
    integral, qerr=quad(lambda q:-stat_derivative(M,N,v,q,tau,.4,.3),0,math.pi,
                        epsabs=1e-9,epsrel=1e-9,limit=150)
    endpoint=thermflow(M,N,v,tau,.4,.3)
    assert abs(integral-endpoint)<1e-8,(integral,endpoint)
    print('R7 thermodynamic q-integral identity PASS',abs(integral-endpoint),flush=True)

    # Gaussian samples illustrate finite-volume thermal smoothing. This is not a proof of the ensemble bound.
    samples=[]
    sigmas=[.04,.2,1.0,10]
    taus=[.01,.025,.06,.14,.3,1.,4.]
    for sigma in sigmas:
        vv=[rng.normal(0,sigma,4*3) for _ in range(20)]
        e0=[];ep=[]
        for v in vv:
            e0.append(eigvalsh(core.realspace_transverse(1,3,0.,.2,-.3,v),check_finite=False))
            ep.append(eigvalsh(core.realspace_transverse(1,3,math.pi,.2,-.3,v),check_finite=False))
        for t in taus:
            fx=np.array([np.sum(fermi(a,t))-np.sum(fermi(b,t)) for a,b in zip(e0,ep)]) / 3
            ss=np.array([np.count_nonzero(a<0)-np.count_nonzero(b<0) for a,b in zip(e0,ep)])/3
            samples.append({'sigma':sigma,'tau':t,'draws':len(vv),'mean_thermal_flow':float(fx.mean()),'mean_zero_flow':float(ss.mean()),
                            'mean_absolute_smoothing':float(np.mean(abs(fx-ss)))})
    fig,ax=plt.subplots(figsize=(7.8,4.5))
    for sigma in sigmas:
        rr=[v for v in samples if v['sigma']==sigma]
        ax.semilogx(taus,[v['mean_thermal_flow'] for v in rr],marker='o',lw=1.2,label=fr'$\sigma/t={sigma:g}$')
    ax.axhline(0,ls='--',linewidth=.7,color='black')
    ax.set_xlabel(r'Thermal energy $\tau/t$');ax.set_ylabel(r'Mean finite-sample $I_\tau/N_\Phi$')
    ax.set_title('R7 finite-temperature smearing of columnar magnetic spectral flow')
    ax.legend(fontsize=8);ax.grid(alpha=.16);fig.tight_layout()
    fig.savefig(FIG/'r7_thermal_magnetic_flow.png',dpi=175);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.8,4.5))
    ss=np.geomspace(.004,20,160)
    for sig in [.03,.1,.4,1.]:
        bound=32*math.log(2)*ss/(math.sqrt(2*math.pi)*sig)
        ax.loglog(ss,bound,label=fr'$\sigma/t={sig:g}$')
    ax.set_xlabel(r'Thermal energy $\tau/t$')
    ax.set_ylabel(r'$32\tau\ln2/(\sqrt{2\pi}\sigma)$')
    ax.set_title('R7 proven thermal-to-zero-temperature error envelope')
    ax.legend(fontsize=8);ax.grid(alpha=.16,which='both');fig.tight_layout()
    fig.savefig(FIG/'r7_thermal_wegner_bound.png',dpi=175);plt.close(fig)
    with (DATA/'r7_site_replacements.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(one_site[0]));w.writeheader();w.writerows(one_site)
    with (DATA/'r7_comparator_checks.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(comparison[0]));w.writeheader();w.writerows(comparison)
    with (DATA/'r7_thermal_samples.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(samples[0]));w.writeheader();w.writerows(samples)
    report={'version':'R7','model':'original R5 Peierls operator beta=pi/2','site_replacements':len(one_site),
            'comparator_checks':len(comparison),'static_derivative_checks':derivative,
            'integrated_static_response':{'endpoint_I':endpoint,'quadrature_I':integral,'quad_error_estimate':qerr,'absolute_difference':abs(endpoint-integral)},
            'analytic_limits':{'thermal_wegner':'32 ln(2) tau/(sqrt(2 pi) sigma)','high_thermal':'4 t/tau',
                'site_change':'2','concentration':'2 exp(-MN epsilon^2 / 8)',
                'weak_thermal':'8 erfc(b/(sqrt(2) sigma)) +16 exp(-(gamma0-b)/tau)',
                'strong_thermal':'8 erf(R/(sqrt(2) sigma)) +16 exp(-(R-5t)/tau)'},
            'finite_n_samples_are_illustrations_not_proof':True}
    with (DATA/'r7_verification.json').open('w') as f:json.dump(report,f,indent=2)
    print('R7 ALL NUMERICAL CHECKS PASS',flush=True)

if __name__=='__main__':main()
