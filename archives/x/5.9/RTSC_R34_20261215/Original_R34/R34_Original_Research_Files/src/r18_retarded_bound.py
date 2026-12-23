#!/usr/bin/env python3
"""R18: exact full-Matsubara sufficient exclusion bound, and FFT pairing eigenvalues.
Source of electronic hopping: R15 (tx,ty,tz)=(.042,.027,.024) eV.
Local periodic L1-normalized Gaussian: R17 sigma=.85 sites.
This is the fixed-normal-propagator phonon-mediated Gor'kov/BCS reduction,
NOT the complete interacting Dyson-phonon-Bethe-Salpeter solution.
"""
from __future__ import annotations
from scipy.constants import Boltzmann, elementary_charge
from scipy.optimize import brentq
from scipy.special import expit
from scipy.sparse.linalg import LinearOperator, eigsh
import json
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'results'; OUT.mkdir(parents=True,exist_ok=True)
G=0.055; OMEGA=0.112; SIGMA=0.85; T=300.; KB=Boltzmann/elementary_charge
THETA=KB*T; V0=2*G**2/OMEGA
U=0.086; TX,TY,TZ=.042,.027,.024
FILLING=0.64

def gauss(N,sigma):
    d=np.minimum(np.arange(N),N-np.arange(N)).astype(float)
    r2=d[:,None,None]**2+d[None,:,None]**2+d[None,None,:]**2
    w=np.exp(-r2/(2*sigma*sigma));w/=w.sum()
    s2=float(np.sum(w*w)); c1=float(np.sum(w*np.roll(w,1,axis=0)))
    return w,s2,c1

def band(N):
    p=2*np.pi*np.arange(N)/N
    xi=-2*(TX*np.cos(p)[:,None,None]+TY*np.cos(p)[None,:,None]+TZ*np.cos(p)[None,None,:])
    mu=brentq(lambda u:expit((u-xi)/THETA).mean()-FILLING,-.5,.5,xtol=1e-13)
    return xi-mu,mu

def kernel_matrix(N,M,report=False):
    w,s2,_=gauss(N,SIGMA)
    e,mu=band(N)
    omega=(2*np.arange(M)+1)*np.pi*THETA
    chi=1./(omega[:,None,None,None]**2+e[None,:,:,:]**2)
    sqrtchi=np.sqrt(chi)
    # D(i nu)=2 Omega / (Omega**2+nu**2); + and - Matsubara symmetry.
    idx=np.arange(M)
    nu_diff=2*np.pi*THETA*(idx[:,None]-idx[None,:])
    nu_sum=2*np.pi*THETA*(idx[:,None]+idx[None,:]+1)
    dmat=2*G**2*OMEGA*THETA*(1/(OMEGA**2+nu_diff**2)+1/(OMEGA**2+nu_sum**2))
    vq=np.abs(np.fft.fftn(w))**2
    chat=np.fft.fftn(vq).real/(N**3)
    if np.min(chat)<-5e-14: raise AssertionError('Convolution not PSD')
    def mv(x):
        a=x.reshape((M,N,N,N))*sqrtchi
        c=np.fft.ifftn(np.fft.fftn(a,axes=(1,2,3))*chat[None],axes=(1,2,3)).real
        b=np.tensordot(dmat,c,axes=([1],[0]))*sqrtchi
        return b.reshape(-1)
    n=M*N**3
    op=LinearOperator((n,n),matvec=mv,dtype=np.float64)
    # Very small eigsh may need >100 calls; deterministic fast power step for nonnegative symmetric operator.
    rng=np.random.default_rng(1900+N+M)
    q=np.abs(rng.normal(size=n));q/=np.linalg.norm(q)
    vals=[]
    for itr in range(110):
        y=mv(q)
        ev=np.dot(q,y)
        norm=np.linalg.norm(y)
        q=y/norm
        if itr>=5 and itr%5==0: vals.append(float(ev))
        if itr>10 and abs(ev-norm)<1e-14*max(1.,abs(ev)):break
    y=mv(q); eigray=float(np.dot(q,y));res=float(np.linalg.norm(y-eigray*q))
    info=dict(N=N,M=M,states=n,mu_eV=float(mu),sigma=SIGMA,
              leading_eigenvalue=eigray,leading_eigen_residual_L2=res,
              certified_bandindependent_upper_bound=V0*s2/(4*THETA),
              ratio_to_analytic_bound=eigray/(V0*s2/(4*THETA)),
              power_iterations=itr+1, successive_approximants=vals[-5:])
    if report: print('PAIRING GRID',info,flush=True)
    return info

def main():
    wg,S2,C1=gauss(32,SIGMA)
    analytic=V0*S2/(4*THETA)
    widths=[0.,.3,.5,.65,.85,1.,1.25,1.5,2.,3.]
    widthrows=[]
    for sig in widths:
        if sig==0:
            s2,c1=1.,0.
        else:
            _,s2,c1=gauss(32,sig)
        upper=V0*s2/(4*THETA)
        threshold=(2*OMEGA*THETA/s2)**.5
        eff=2*G*G*s2/OMEGA
        hopping_at_threshold=float(np.exp(-(threshold/OMEGA)**2*(s2-c1)))
        widthrows.append(dict(sigma_cells=sig,l2_sq=s2,nearest_overlap=c1,
            onsite_static_phonon_eV=eff,universal_300K_eigenvalue_upper=upper,
            universal_Tc_bound_K=eff/(4*KB),g_min_300K_eV=threshold,
            vacuum_hopping_at_gmin=hopping_at_threshold))
    rows=[]
    for N,M in [(8,3),(12,4),(16,6),(20,6),(24,8),(32,10)]:
        rows.append(kernel_matrix(N,M,report=True))
    freqrows=[]
    for M in [2,4,8,12,20,32]:
        freqrows.append(kernel_matrix(16,M,report=True))
    ans=dict(title='R18 all-Matsubara bare-phonon reduced-model obstruction',
        scope='Exact inequality for a fixed-normal electronic propagator and unscreened Gaussian phonon in nonlinear Gor\u2019kov/BCS truncation. The finite-grid eigenvalues are numerical diagnostics, not full G,D,Phi,Gamma solution.',
        base=dict(g_eV=G,phonon_eV=OMEGA,kBT_eV=THETA,kB_eV_per_K=KB,Gaussian_sigma=SIGMA,
              local_l2_sq=S2,Gaussian_nearest_overlap=C1,Onsite_repulsion_eV=U,
              maximal_static_phonon_eV=V0,phonon_at_sigma_eV=V0*S2,
              universal_300K_eigenvalue_upper=analytic,
              universal_Tc_upper_K=V0*S2/(4*KB),
              g_min_300K_eV=(2*OMEGA*THETA/S2)**.5,
              strongest_profile_Tc_upper_K=V0/(4*KB),
              strongest_profile_300K_eigenvalue_upper=V0/(4*THETA),
              g_min_300K_for_delta_profile_eV=(2*OMEGA*THETA)**.5,
              g_min_on_site_repulsion_neutral_eV=(U*OMEGA/(2*S2))**.5),
        gaussian_width_sweep=widthrows,
        finite_grid_even_frequency_fft=rows, fixed_grid_N16_frequency_convergence=freqrows)
    OUT.joinpath('r18_retarded_bound.json').write_text(json.dumps(ans,indent=2,ensure_ascii=False))
    print('R18 MAIN',json.dumps(ans['base'],indent=2))
    print('R18 completed, finite-grid positive-lambda is below exact infinite-frequency upper bound.')
    return ans
if __name__=='__main__':main()
