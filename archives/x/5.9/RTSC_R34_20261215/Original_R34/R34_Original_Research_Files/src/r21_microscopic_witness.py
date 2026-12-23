#!/usr/bin/env python3
"""R21 constructive but projected Gaussian Holstein-Hubbard BCS benchmark.

No independently inserted attractive Hubbard term: microscopic phonon and screened
repulsion determine every real-space pair-interaction coefficient.  The derivation
and limitations of LF zero-phonon compression and BCS decoupling are explicit.
"""
import numpy as np
from scipy.special import expit
from scipy.optimize import brentq
from scipy.constants import Boltzmann, elementary_charge
import json, argparse, os
from pathlib import Path
KB=Boltzmann/elementary_charge
T=300.0
SIGMA=.15
OMEGA=.30
G=.32
U0=.070
U1=.016
TX=np.array([.042,.027,.024])*12.0
DENSITY=1.28


def setup(N,sigma=SIGMA,g=G,Omega=OMEGA,tx=TX):
    r=np.minimum(np.arange(N),N-np.arange(N)).astype(float)
    coords=np.meshgrid(r,r,r,indexing='ij')
    normd=np.sqrt(sum(x*x for x in coords))
    w=np.exp(-(normd*normd)/(2*sigma*sigma));w/=w.sum()
    C=np.fft.ifftn(np.abs(np.fft.fftn(w))**2).real
    W2=float(C[0,0,0]); overlaps=np.array([float(C[tuple((1 if j==i else 0) for j in range(3))]) for i in range(3)])
    V=U1*np.exp(-normd)-(2*g*g/Omega)*C
    V[0,0,0]+=U0
    static_onsite=float(V[0,0,0]);
    hopping=tx*np.exp(-(g/Omega)**2*(W2-overlaps))
    k=2*np.pi*np.arange(N)/N
    c=np.cos(k);s=np.sin(k)
    eps=-2*(hopping[0]*c[:,None,None]+hopping[1]*c[None,:,None]+hopping[2]*c[None,None,:])
    velocities=[2*hopping[0]*s[:,None,None],2*hopping[1]*s[None,:,None],2*hopping[2]*s[None,None,:]]
    curvs=[2*hopping[0]*c[:,None,None],2*hopping[1]*c[None,:,None],2*hopping[2]*c[None,None,:]]
    res=dict(N=N,r=r,w=w,C=C,V=V,W2=W2,overlaps=overlaps,hopping=hopping,eps=eps,
             velocities=velocities,curvs=curvs,offsite_l1=sum(abs(V).flat)-abs(static_onsite))
    return res


def meanfield(N,verbose=False,return_field=False,sigma=SIGMA,g=G,Omega=OMEGA):
    a=setup(N,sigma=sigma,g=g,Omega=Omega)
    eps,V=a['eps'],a['V'];theta=KB*T
    def occ(mu,Delta):
        xi=eps-mu;E=np.sqrt(xi*xi+Delta*Delta)
        ta=np.tanh(E/(2*theta))
        return float(1-np.mean(xi/E*ta))
    muN=brentq(lambda mu:2*expit((mu-eps)/theta).mean()-DENSITY,-4,4,xtol=1e-14)
    # Full nonlocal pairing kernel via Fourier transform of microscopic V(r).
    onsite=a['V'][0,0,0]
    from scipy.optimize import root
    def onsite_condition(x):
        mu,d=x
        xi=eps-mu;E=np.sqrt(xi*xi+d*d);ta=np.tanh(E/(2*theta))
        return [1+onsite*np.mean(ta/(2*E)),1-np.mean(xi/E*ta)-DENSITY]
    x=root(onsite_condition,[muN,.15],tol=1e-11)
    if np.linalg.norm(x.fun)>1e-9 or x.x[1]<=0:raise AssertionError(('onsite gap solve',x.message,x.fun,x.x))
    mu,Delta=x.x
    z=np.full_like(eps,Delta)
    for iteration in range(3000):
        E=np.sqrt((eps-mu)**2+z*z)
        F=z*np.tanh(E/(2*theta))/(2*E)
        znew=-np.fft.ifftn(V*np.fft.fftn(F)).real
        # Same chemical potential adjusted for selected fixed density
        mu_target=brentq(lambda u:occ(u,znew)-DENSITY,-4,4,xtol=1e-12)
        olderr=np.max(abs(znew-z)); z=.6*z+.4*znew;mu=.6*mu+.4*mu_target
        if olderr<2e-13 and abs(mu-mu_target)<2e-13:break
    xi=eps-mu;E=np.sqrt(xi*xi+z*z);ta=np.tanh(E/(2*theta))
    Fr=z*ta/(2*E)
    newgap=-np.fft.ifftn(V*np.fft.fftn(Fr)).real
    residual=float(np.max(abs(z-newgap)))
    ncalc=occ(mu,z)
    if not residual<5e-10 or abs(ncalc-DENSITY)>5e-10:raise AssertionError(('BCS convergence',residual,ncalc,iteration))
    # For a nonlocal pairing kernel a physical EM vertex includes Peierls
    # phases of bond pairs. The local s-wave comparator is computed exactly
    # and provides the gauge-covariant reference (NOT full V(r) response).
    K=[];Kv=[];Knormal=[]
    chi=np.clip(E/(2*theta),0,100)
    for axis in range(3):
        vel=a['velocities'][axis]
        curv=a['curvs'][axis]
        A=float(np.mean(curv*(1-xi/E*ta)-vel**2/(2*theta)/np.cosh(chi)**2))
        B=float(np.mean(vel**2*z*z/(E**3)*(ta-chi/np.cosh(chi)**2)))
        K.append(A)
        Kv.append(B)
        En=np.abs(eps-muN)
        normal=float(np.mean(curv*(2*expit((muN-eps)/theta)) - vel**2/(2*theta)/np.cosh(En/(2*theta))**2))
        Knormal.append(normal)
    out={
       'N':N,'T_K':T,'kBT_eV':theta,'sigma_sites':sigma,
       'omega_eV':Omega,'g_eV':g,'U0_eV':U0,'U1_eV':U1,'t_bare_eV':TX.tolist(),
       't_vac_eV':a['hopping'].tolist(),'n_total_per_site':DENSITY,
       'S2':a['W2'],'nearest_overlap':a['overlaps'].tolist(),
       'V_onsite_eV':a['V'][0,0,0],'V_offsite_abs_l1_eV':a['offsite_l1'],
       'V_offsite_induced_l1_bound_eV':2*g*g/Omega*(1-a['W2']),
       'mu_normal_eV':muN,'mu_SC_eV':mu,
       'onsite_reference_Delta_eV':float(Delta),
       'full_V_pairing_Delta_min_eV':float(z.min()),
       'full_V_pairing_Delta_max_eV':float(z.max()),
       'full_V_pairing_Delta_mean_eV':float(z.mean()),
       'full_V_pairing_residual_eV':residual,
       'density_residual':abs(ncalc-DENSITY),
       'full_V_curvature_frozen_pair_KxKyKz_eV':K,
       'alternative_by_parts_KxKyKz_eV':Kv,
       'normal_curvature_KxKyKz_eV':Knormal,
       'iterations':iteration+1,
       'IMPORTANT_SCOPE':'Finite-temperature BCS of zero-phonon Lang-Firsov compression. Full nonlocal interaction retained in anomalous gap. Frozen-pair bubble electromagnetic curvature is a diagnostic; exact conserving transverse vertex of full electron-phonon system not certified.'}
    if verbose:print(json.dumps(out,indent=2))
    return (out,z) if return_field else out

def main():
    import sys
    p=Path(__file__).resolve().parent.parent/'results'
    p.mkdir(exist_ok=True)
    out=[]
    for N in (24,32,48,64,96):
        x=meanfield(N,verbose=True)
        out.append(x)
    (p/'r21_constructive_screen.json').write_text(json.dumps({'data':out},indent=2))
if __name__=='__main__':main()
