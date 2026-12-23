#!/usr/bin/env python3
"""R12: exact shifted-Gaussian fractional moment, exponent thresholds,
vertex-Schur identities, finite unitary diagnostics. These tests do NOT infer
thermodynamic EFC from a finite matrix; that implication is analytic.
"""
from pathlib import Path
import json, math, sys, csv
import numpy as np
from scipy.special import gamma
from scipy.integrate import quad
from scipy.linalg import eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from r11_strong_gaussian_localization import build_open

R=Path(__file__).resolve().parent.parent
(R/'data').mkdir(exist_ok=True);(R/'figures').mkdir(exist_ok=True)

def gauss_constant(s):
    return 2**(-s/2)*gamma((1-s)/2)/np.sqrt(np.pi)

def lambda_s(s, sigma):
    return 2*gauss_constant(s)*(4+2**(1-s))*sigma**(-s)

def critical(s):
    return (2*gauss_constant(s)*(4+2**(1-s)))**(1/s)

def shift_integral(s,a):
    # x-a= +/-u; integrate u^-s against both sides of the shifted Gaussian
    def term(sign):
        return quad(lambda u: u**(-s)*np.exp(-.5*(a+sign*u)**2)/np.sqrt(2*np.pi),
                    0,np.inf,epsabs=3e-10, epsrel=4e-10, limit=300)[0]
    return term(-1)+term(1)

def schur_and_dynamics(shape,sigma,seed):
    rng=np.random.default_rng(seed); nx,ny,nz=shape
    V=rng.normal(0.,sigma,np.prod(shape)); H=build_open(nx,ny,nz,V)
    assert np.linalg.norm(H-H.conj().T)<1e-11
    energy=.331
    A=H-energy*np.eye(len(H)); Q=A[2:,2:]; invQ=np.linalg.inv(Q)
    S=A[:2,:2]-A[:2,2:]@invQ@A[2:,:2]
    test=np.linalg.inv(A)
    err=float(np.linalg.norm(test[:2,:2]-np.linalg.inv(S)))
    assert err<1e-10
    e,U=eigh(H)
    alpha=np.zeros(len(e),complex); idx=2*(1+nx*(1+ny*1)); alpha[idx]=1
    coeff=U.conj().T@alpha
    # 3x3x3 open box centered at (1,1,1)
    loc=np.array([(i%nx,(i//nx)%ny,i//(nx*ny)) for i in range(nx*ny*nz)])
    zz=np.repeat((loc[:,2]-1.)**2,2)
    times=[0.,.1,1.,2.,4.,8.]
    moments=[]
    for T in times:
        evolved=U@(np.exp(-1j*e*T)*coeff)
        moments.append(float(np.dot(zz,np.abs(evolved)**2)))
        assert abs(np.vdot(evolved,evolved)-1)<5e-13
    return dict(box='x'.join(map(str,shape)),sigma_over_t=sigma,seed=seed,
                schur_error=err,times=times,wavepacket_z_second_moment=moments,
                unitary_norm_error_bound=5e-13)

def main():
    s=.8
    G=gauss_constant(s)
    shifts=[0.,.1,.5,1.,2.,3.,5.,8.]
    tests=[]
    for a in shifts:
        value=shift_integral(s,a)
        if value>G+1e-7: raise RuntimeError((a,value,G))
        tests.append(dict(shift=a,numerical_integral=value,upper_bound=G,pass_flag=True))
    assert abs(shift_integral(s,0.)-G)<2e-8
    thresholds={str(x):critical(x) for x in [.5,.6,.7,.75,.8,.85]}
    val=lambda_s(s,256.)
    assert 0<val<.5
    assert abs(critical(.5)-346.9189599484)<1e-7
    assert abs(critical(s)-106.56178327509)<2e-7
    # Exact factorized displacement geometric series -- no finite-grid extrapolation in proof.
    q=.25
    exact=2*q*(1+q)**3/(1-q)**5
    L=35
    n=np.arange(-L,L+1)
    approx=(np.sum(q**np.abs(n))**2)*np.sum(n*n*q**np.abs(n))
    assert abs(exact-approx)<1e-10
    samples=[schur_and_dynamics((3,3,3),sigma,seed) for sigma,seed in [(256,351),(400,352),(1024,353)]]
    sigmas=np.geomspace(65,3200,240)
    fig,ax=plt.subplots(figsize=(8.1,4.8))
    for sp in [.5,.7,.8]:
        ax.plot(sigmas,[lambda_s(sp,z) for z in sigmas],label=fr'$s={sp:g}$')
    ax.axhline(1,ls='--',c='black',lw=.9,label='strict FMM contraction threshold')
    ax.axhline(.5,ls=':',c='gray',lw=.9)
    ax.axvline(256,c='black',ls=':',lw=.9)
    ax.scatter([256],[val],marker='o',zorder=3)
    ax.set_ylim(0,2);ax.set_xscale('log');ax.set_xlabel(r'Gaussian disorder strength $\sigma/t$')
    ax.set_ylabel(r'Exact-Gaussian contraction factor $\lambda_s$')
    ax.set_title('R12: exact Gaussian fractional moments for the original two-orbital Weyl hopping')
    ax.legend();ax.grid(alpha=.18);fig.tight_layout()
    fig.savefig(R/'figures/r12_exact_gaussian_threshold.png',dpi=170)
    plt.close(fig)
    obj={
      'date_kst':'2026-11-19',
      'exact_gaussian_constant_at_s_4_5':float(G),
      's':s,
      'sigma_contraction_threshold_over_t':float(critical(s)),
      'sigma_convenient_over_t':256,
      'lambda_at_256':float(val),
      'thresholds_other_exponents':thresholds,
      'shifted_gaussian_integral_tests':tests,
      'weighted_geometric_series':{'q':q,'exact':float(exact),'finite_truncation':float(approx),'error':float(abs(exact-approx))},
      'finite_lattice_Schur_and_unitarity_tests':samples,
      'scope':'Exact Gaussian integral and Schur algebra; finite dynamics are diagnostics only. Thermodynamic EFC imports published localization interface and follows the cumulative proof.',
      'prior_original_R11_file_unmodified':True
    }
    (R/'data/r12_verification.json').write_text(json.dumps(obj,indent=2)+'\n')
    with (R/'data/r12_thresholds.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['s','exact_Gs','critical_sigma_over_t'])
        for sp in np.linspace(.4,.9,51):w.writerow([sp,gauss_constant(sp),critical(sp)])
    print('R12',json.dumps({k:obj[k] for k in ('exact_gaussian_constant_at_s_4_5','sigma_contraction_threshold_over_t','lambda_at_256')},indent=2))
    print('PASS shifted Gaussian',len(tests),'Schur and unitarity',len(samples),'weighted sum')
if __name__=='__main__':main()
