#!/usr/bin/env python3
"""R6: independently executable finite-volume certificates for Gaussian columnar Weyl magnetic spectral flow.

The proof is in paper.tex, Section R6. Numerical checks are not substituted for proofs.
Model matrices imported from the unmodified, cumulative R5 reproducer.
"""
from __future__ import annotations
import csv, json, math, importlib.util
from pathlib import Path
import numpy as np
from scipy.linalg import eigvalsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data'; FIG=ROOT/'figures'; DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('r5core',Path(__file__).with_name('r5_magnetic_thermodynamic.py'))
core=importlib.util.module_from_spec(spec); spec.loader.exec_module(core)
R5G=core.GAMMA

def flow(mx,ly,v,theta_x=0.,theta_y=0.):
    n0=int(np.count_nonzero(eigvalsh(core.realspace_transverse(mx,ly,0.,theta_x,theta_y,v),check_finite=False)<0.))
    npi=int(np.count_nonzero(eigvalsh(core.realspace_transverse(mx,ly,np.pi,theta_x,theta_y,v),check_finite=False)<0.))
    return n0-npi

def spectral_norm_bound():
    # Each x- and y-hopping Bloch contribution has norm t, and z=pi mass = -3t.
    # Thus ||B(q)|| <= 5t for all q in [0,pi], all boundary phases.
    return 5.

def main():
    rng=np.random.default_rng(20261117)
    report={'version':'R6', 'model':'original 2-orbital beta=pi/2 Peierls lattice', 'gamma0_over_t':R5G}
    # One-site replacement: scalar 2x2 diagonal perturbation gives
    # |delta [n_-(H0)-n_-(Hpi)]|<=2 (both endpoint counts move in same direction).
    one_site=[]
    for mx,ly in [(1,3),(2,3),(2,4)]:
        n=4*mx*ly
        for trial in range(12):
            v=rng.normal(0,.8,n); k=int(rng.integers(n))
            replacement=float(rng.uniform(-10,10))
            w=v.copy();w[k]=replacement
            theta_x=float(rng.uniform(-np.pi,np.pi));theta_y=float(rng.uniform(-np.pi,np.pi))
            f=flow(mx,ly,v,theta_x,theta_y)
            fnew=flow(mx,ly,w,theta_x,theta_y)
            assert abs(fnew-f)<=2,(mx,ly,k,f,fnew)
            one_site.append({'M':mx,'N':ly,'index_original':f,'index_replaced':fnew,'change':fnew-f})
    report['one_site_replacement']={'cases':len(one_site),'max_abs_index_change':max(abs(x['change']) for x in one_site),'all_pass':True}
    print('R6 single-site bounded difference PASS',len(one_site),flush=True)
    # Two *opposite regime* deterministic controls checked on true 2D matrices.
    # Weak: clip large |V| to b<gamma, and |SF-SF_clip|<=2 K.
    # Strong: replace all |V|<=R with R>5, and |SF|<=2 K.
    comparison=[]
    for mx,ly,theta_x,theta_y in [(1,3,0.,0.),(2,3,.41,.83),(2,4,np.pi,np.pi)]:
        n=4*mx*ly
        for sigma in [.003,.012,.04,.1,.5,1.5,5.,15.,60.]:
            v=rng.normal(0,sigma,n)
            f=flow(mx,ly,v,theta_x,theta_y)
            b=.95*R5G
            k_large=int(np.count_nonzero(abs(v)>b))
            vclip=np.clip(v,-b,b)
            fclip=flow(mx,ly,vclip,theta_x,theta_y)
            assert fclip==mx*ly
            assert abs(f-fclip)<=2*k_large
            R=5.05
            k_weak=int(np.count_nonzero(abs(v)<=R))
            vlarge=v.copy();vlarge[abs(v)<=R]=R
            flarge=flow(mx,ly,vlarge,theta_x,theta_y)
            assert flarge==0,('strong diagonal domination',mx,ly,sigma,flarge)
            assert abs(f)<=2*k_weak,('strong rare sites',mx,ly,sigma,f,k_weak)
            comparison.append({'M':mx,'N':ly,'sigma':sigma,'flow':f,'flux':mx*ly,'K_large':k_large,'weak_error_cap':2*k_large,'K_weak':k_weak,'strong_abs_cap':2*k_weak})
    report['rare_site_tests']={'cases':len(comparison),'all_pass':True}
    with (DATA/'r6_rare_site_checks.csv').open('w',newline='') as fp:
        ww=csv.DictWriter(fp,fieldnames=list(comparison[0]));ww.writeheader();ww.writerows(comparison)
    print('R6 both deterministic rare-site controls PASS',len(comparison),flush=True)
    # Reproducible medium-size independent Gaussian data; values illustrate, do not establish asymptotic theorem.
    samples=[]
    for mx,ly,sigma,nsamp in [(1,4,.01,24),(2,4,.01,16),(1,4,.2,24),(2,4,.2,16),(1,4,2.,24),(2,4,2.,16),(1,4,20.,24),(2,4,20.,16)]:
        vals=[]
        for _ in range(nsamp):
            v=rng.normal(0,sigma,4*mx*ly)
            vals.append(flow(mx,ly,v)/(mx*ly))
        samples.append({'M':mx,'N':ly,'flux':mx*ly,'sigma':sigma,'sample_count':nsamp,'mean_flow_per_flux':float(np.mean(vals)),'sd_flow_per_flux':float(np.std(vals,ddof=1)),'min':min(vals),'max':max(vals)})
    with (DATA/'r6_finite_size_samples.csv').open('w',newline='') as fp:
        ww=csv.DictWriter(fp,fieldnames=list(samples[0]));ww.writeheader();ww.writerows(samples)
    report['finite_size_samples']=samples
    report['theoretical_bounds']={'single_site_SF_change':2,'mcdiarmid_two_sided':'2 exp(-MN epsilon^2/8)',
        'low_sigma_relative_bound':'8 erfc(b/(sqrt(2)*sigma)), any b<gamma0',
        'high_sigma_absolute_bound':'8 erf(R/(sqrt(2)*sigma)), any R>5t',
        'mean_open_block_bias':'16(1/w+1/h) for integer w divisible by 4'}
    sigmas=np.geomspace(.0007,300,400)
    b=.95*R5G;R=5.05
    plow=np.array([math.erfc(b/(math.sqrt(2)*x)) for x in sigmas])
    qhigh=np.array([math.erf(R/(math.sqrt(2)*x)) for x in sigmas])
    fig,ax=plt.subplots(figsize=(8.0,4.9))
    ax.loglog(sigmas, np.minimum(8*plow,20),label=r'Weak disorder: $|\rho_\sigma-1| \leq 8P(|V|>b)$')
    ax.loglog(sigmas, np.minimum(8*qhigh,20),label=r'Strong disorder: $|\rho_\sigma| \leq 8P(|V|\leq R)$')
    ax.axhline(1,color='gray',lw=.7,ls='--');ax.set_xlabel(r'Gaussian standard deviation $\sigma/t$');ax.set_ylabel('Rigorous upper bounds (clipped at 20 for display)')
    ax.set_title('R6 complementary small- and large-disorder index-density bounds')
    ax.grid(True,which='both',alpha=.18);ax.legend(fontsize=8);fig.tight_layout()
    fig.savefig(FIG/'r6_disorder_density_envelopes.png',dpi=160);plt.close(fig)
    with (DATA/'r6_verification.json').open('w') as fp: json.dump(report,fp,indent=2)
    print('R6 all finite-matrix reproducibility checks PASS',flush=True)
    return report
if __name__=='__main__':main()
