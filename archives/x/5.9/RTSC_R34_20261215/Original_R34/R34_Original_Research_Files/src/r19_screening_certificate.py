#!/usr/bin/env python3
"""R19 screened Gaussian phonon: analytic continuum static-bubble bound,
normal-state lattice-RPA phonon feedback, and matched finite-grid
Matsubara pairing eigenvalues. Both calculations use the R17 local
Holstein-Gaussian interaction and R15 hopping. The RPA polarization
uses the NORMAL spin-degenerate free/Hartree-shifted band, not a
superconducting Dyson or conserving Bethe-Salpeter solution.
"""
from __future__ import annotations
import json, argparse
from pathlib import Path
import numpy as np
from scipy.constants import Boltzmann, elementary_charge
from scipy.special import expit
from scipy.optimize import brentq

BASE=Path(__file__).resolve().parent.parent
TH=Boltzmann*300/elementary_charge
BETA=1/TH
G=0.055; OM=.112; SIG=.85
TX=.042; TY=.027; TZ=.024
FILL=.64

def band(N):
    a=2*np.pi*np.arange(N)/N
    energy=-2*(TX*np.cos(a)[:,None,None]+TY*np.cos(a)[None,:,None]+TZ*np.cos(a)[None,None,:])
    mu=brentq(lambda x:float(expit((x-energy)/TH).mean()-FILL),-.5,.5,xtol=2e-14)
    return energy-mu, mu

def profile(N):
    d=np.minimum(np.arange(N),N-np.arange(N))
    r2=d[:,None,None]**2+d[None,:,None]**2+d[None,None,:]**2
    w=np.exp(-r2/(2*SIG**2));w/=w.sum()
    return w, np.abs(np.fft.fftn(w))**2

def analytic_enclosure(mu,s2):
    chi_bound=(1+1/np.cosh(mu/(2*TH))**2)/(4*TH)
    lam0=G*G*s2/(2*OM*TH)
    rho=(2*G*G/OM)*chi_bound
    return dict(chi_bound_eV_inv=float(chi_bound),nominal_mu_eV=float(mu),
        chi_criterion_eV_inv=float((1-lam0)*OM/(2*G*G)),
        rho_max=float(rho),phonon_enhancement_cap=float(1/(1-rho)),
        no_gap_parameter=float(lam0/(1-rho)),
        bare_no_gap_parameter=float(lam0),
        reciprocal_bare_parameter=float(1/lam0),
        kBT_eV=float(TH))

def polarizations(N,M,xi):
    """Discrete normal-band Lindhard, q is commensurate with electronic grid."""
    freq=2*np.pi*TH*np.arange(2*M)
    f=expit(-xi/TH)
    ans=np.zeros((len(freq),N,N,N),float)
    for i in range(N):
      for j in range(N):
        for k in range(N):
          d=np.roll(xi,(-i,-j,-k),axis=(0,1,2))-xi
          df=f-np.roll(f,(-i,-j,-k),axis=(0,1,2))
          near=np.abs(d)<1e-11
          if np.any(near):
              quot=np.zeros_like(d)
              quot[near]=f[near]*(1-f[near])/TH
              quot[~near]=df[~near]/d[~near]
          else:
              quot=df/d
          ans[0,i,j,k]=float(2*quot.mean())
          if len(freq)>1:
            den=d[None]**2+freq[1:,None,None,None]**2
            ans[1:,i,j,k]=2*np.mean(df[None]*d[None]/den,axis=(1,2,3))
    if ans.min() < -1e-10:raise AssertionError('negative susceptibility')
    return ans

def top_eigenvalue(v_lq, xi, M, itmax=150):
    N=xi.shape[0]
    wn=(2*np.arange(M)+1)*np.pi*TH
    sqrtchi=np.sqrt(1/(wn[:,None,None,None]**2+xi[None]**2))
    kernelhat=np.fft.fftn(v_lq, axes=(1,2,3)).real/(N**3)
    inds=np.arange(M)
    labels_diff=np.abs(inds[:,None]-inds[None,:]); labels_sum=inds[:,None]+inds[None,:]+1
    def mv(x):
        f=np.fft.fftn(x.reshape(M,N,N,N)*sqrtchi,axes=(1,2,3))
        v=np.zeros_like(f)
        for n in range(M):
            for m in range(M):
                v[n]+=TH*(kernelhat[labels_diff[n,m]]+kernelhat[labels_sum[n,m]])*f[m]
        z=np.fft.ifftn(v,axes=(1,2,3)).real*sqrtchi
        return z.ravel()
    rng=np.random.default_rng(1919)
    q=np.abs(rng.standard_normal(M*N**3));q/=np.linalg.norm(q)
    for it in range(itmax):
        z=mv(q); norm=np.linalg.norm(z)
        if norm<1e-15:break
        q=z/norm
    z=mv(q); eig=float(q@z); res=float(np.linalg.norm(z-eig*q))
    return dict(largest_ritz=float(eig),residual_norm=float(res),iterations=itmax)

def run(N=16,M=6):
    xi,mu=band(N)
    w,wq=profile(N)
    s2=float(np.sum(w*w))
    cert=analytic_enclosure(mu,s2)
    if not cert['no_gap_parameter']<1: raise AssertionError('analytic R19 criterion not passed')
    chi=polarizations(N,M,xi)
    if np.max(chi) > cert['chi_bound_eV_inv']+1e-8:
        raise AssertionError('analytic continuum susceptibility enclosure violated')
    omdiff=2*np.pi*TH*np.arange(2*M)
    bareden=(OM**2+omdiff[:,None,None,None]**2)
    renorm=2*OM*G**2*wq[None]*chi
    den=bareden-renorm
    if not den.min()>0:raise AssertionError('normal RPA imaginary-frequency unstable')
    barevq=(2*G**2*OM*wq[None])/bareden
    dressedvq=(2*G**2*OM*wq[None])/den
    ratio=np.divide(dressedvq,barevq,out=np.ones_like(barevq),where=barevq>1e-35)
    sigmax=float(np.max(wq*chi[0]))
    bare=top_eigenvalue(barevq,xi,M)
    dressed=top_eigenvalue(dressedvq,xi,M)
    # exact q=0, nu_l !=0 density conservation of the free fermion bubble
    q0_density_ward=float(np.max(np.abs(chi[1:,0,0,0])))
    record=dict(temperature_K=300,scope='Normal-band Hartree/RPA screened phonon and fixed-normal-propagator Gor\u2019kov pairing. No superconducting G-dependent polarization or conserving SC current vertex solved.',
        electrons=dict(N=N,M=M,mu_eV=float(mu),filling_one_spin_one_orbital=FILL,hoppings_eV=[TX,TY,TZ]),
        spatial_Gaussian=dict(sigma_cells=SIG,local_l2_sq=s2),
        theorem=cert,
        polarizability=dict(discrete_max_static_chi_eV_inv=float(chi[0].max()),
            discrete_chi_zero_momentum_eV_inv=float(chi[0,0,0,0]),
            max_gaussian_weighted_static_chi_eV_inv=sigmax,
            normal_state_charge_ward_max_nonzero_frequency=q0_density_ward,
            minimum_phonon_inverse_denominator_eV2=float(den.min()),
            max_dressed_to_bare_ratio=float(ratio.max()),
            max_dressed_to_bare_ratio_static=float(ratio[0].max())),
        pairing_eigenvalues=dict(undressed=bare,normal_RPA_screened=dressed))
    out=BASE/'results';out.mkdir(exist_ok=True)
    (out/f'r19_screening_N{N}_M{M}.json').write_text(json.dumps(record,indent=2,ensure_ascii=False))
    print('R19',json.dumps(record,indent=2),flush=True)
    return record

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--N',type=int,default=16);p.add_argument('--M',type=int,default=6)
    args=p.parse_args();run(args.N,args.M)
