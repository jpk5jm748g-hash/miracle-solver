#!/usr/bin/env python3
"""R26 microscopic finite-volume transverse Peierls-field diagnostic.

Uses original R23 two-channel 2x2x2 Gaussian local-phonon Hamiltonian,
Nup=Ndown=1, NO oscillator-vacuum projection. A_y(x)=a*(-1)^x on the
noncontractible y seam; x direction retains the Mobius channel exchange.
Only the TOTAL boson Galerkin cutoff M=1/2 is diagonalized: it is NOT
certified at the infinite-Fock level and NOT a bulk Meissner response.
"""
import json,time,math,sys,argparse
from pathlib import Path
import numpy as np
from scipy.sparse import kron, eye, diags
from scipy.sparse.linalg import eigsh
from scipy.constants import Boltzmann, elementary_charge
from r23_mobius_3d_cluster import (ORBS,IXORB,CELLS,NC,NO,NE,OMEGA,G,T,
                                        electronic,one_body,phonons)
ROOT=Path(__file__).resolve().parent.parent
THETA=Boltzmann*300/elementary_charge

def one_body_transverse(a):
    h=np.zeros((NO,NO),dtype=complex)
    for idx,(r,ch) in enumerate(ORBS):
        for ax in range(3):
            s=list(r);s[ax]=(s[ax]+1)%2;s=tuple(s)
            xcross=(ax==0 and r[0]==1)
            ycross=(ax==1 and r[1]==1)
            nxt=1-ch if xcross else ch
            jj=IXORB[(s,nxt)]
            if ycross: phase=2*math.pi*a*((-1)**r[0])
            else: phase=0.0
            v=-T[ax]*np.exp(1j*phase)
            h[idx,jj]+=v;h[jj,idx]+=v.conjugate()
    return h

def system_transverse(a,M):
    he0,rho=electronic(0.)
    dh=one_body_transverse(a)-one_body(0.)
    he=he0+kron(dh,eye(NO,format='csr'),format='csr')+kron(eye(NO,format='csr'),dh,format='csr')
    nb,occ,bops=phonons(M)
    H=kron(he,eye(nb,format='csr'),format='csr')+kron(eye(NE,format='csr'),diags(OMEGA*occ,format='csr'),format='csr')
    for i in range(NC):
        H+=G*kron(diags(rho[:,i],format='csr'),bops[i],format='csr')
    return H,occ

def evaluate(a,M=1,k=40):
    start=time.monotonic()
    H,occ=system_transverse(a,M)
    k=min(k,H.shape[0]-2)
    vals,vec=eigsh(H,k=k,which='SA',tol=1e-9,maxiter=20000)
    order=np.argsort(vals);vals=vals[order];vec=vec[:,order]
    norm=np.exp(-(vals-vals[0])/THETA)
    z=float(norm.sum())
    missing=(H.shape[0]-k)*math.exp(-(vals[-1]-vals[0])/THETA)/z
    F_low=float(vals[0]-THETA*math.log(z))
    nb=len(occ)
    P=np.zeros((NO,NO),complex)
    for j in range(k):
        state=vec[:,j].reshape(NO,NO,nb)
        b=np.array([state[u,u,:] for u in range(NO)])
        P+=(norm[j]/z)*(b.conj()@b.T)
    lpair=np.linalg.eigvalsh(P)
    r=np.linalg.norm(H@vec-vec*vals,axis=0)
    out={'field_amplitude_h_over_e':a,'M_total_boson_cutoff':M,
         'Hilbert_dim':H.shape[0],'count_low_eigenpairs':k,
         'F_low_eV':F_low,'F_full_cut_eV_in':[F_low-THETA*math.log1p(missing),F_low],
         'missing_thermal_weight_upper_within_cutoff':missing,
         'max_eigensolver_residual_eV':float(max(r)),
         'pair_lambda_max_low_spectrum':float(lpair[-1]),
         'pair_lambda_max_per_orbital_low_spectrum':float(lpair[-1]/NO),
         'pair_trace_low_spectrum':float(np.trace(P).real),
         'elapsed_seconds':time.monotonic()-start}
    return out

def gauge_test(a=.04):
    h=one_body_transverse(a)
    ph=np.array([.13*(r[0]-r[1])+.025*ch for r,ch in ORBS])
    U=np.diag(np.exp(1j*ph))
    hg=U@h@U.conj().T
    return {'gauge_covariance_unitary_hermiticity_error_eV':float(np.linalg.norm(hg-hg.conj().T)),
            'max_one_body_gauge_eigenvalue_shift_eV':float(np.max(abs(np.linalg.eigvalsh(hg)-np.linalg.eigvalsh(h))))}

def main():
    cli=argparse.ArgumentParser();cli.add_argument('--M',type=int,default=1);cli.add_argument('--k',type=int,default=40)
    cli.add_argument('--a',type=float,default=.035);args=cli.parse_args()
    assert np.max(abs(one_body_transverse(0)-one_body(0)))<1e-13
    rows=[evaluate(a,args.M,args.k) for a in (0.,args.a)]
    sec=2*(rows[1]['F_low_eV']-rows[0]['F_low_eV'])/(args.a**2)
    err=2*THETA*(math.log1p(rows[0]['missing_thermal_weight_upper_within_cutoff'])+
                 math.log1p(rows[1]['missing_thermal_weight_upper_within_cutoff']))/(args.a**2)
    out={'metadata':{'T_K':300,'cells':'2x2x2','two_orbital_channels':True,
         'Gaussian_sigma':.15,'phonons_per_cell':1,'omega_eV':OMEGA,
         'coupling_eV':G,'Mobius_exchange':'x seam orbital swap',
         'transverse_field':'Peierls A_y(x)=a*(-1)^x on the y seam',
         'fixed_Nup_Ndown':[1,1],'no_phonon_vacuum_projection':True},
         'row_data':rows,'transverse_finite_flux_secant_eV':sec,
         'finite_cutoff_omitted_thermal_eigenstate_secant_error_eV':err,
         'gauge_invariance_check':gauge_test(),
         'scope':'This is a finite 3D microscopic cluster with M total-boson truncation. Neither M nor thermodynamic limit is certified here; a finite-q finite-volume secant is not bulk Meissner stiffness.'}
    path=ROOT/'results/r26_transverse_3d.json'
    path.write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__': main()
