#!/usr/bin/env python3
"""R5: explicit Euclidean 3-D curved solid torus, parity-twisted seam.

The signed 3-D P1 tetrahedral solve is a NUMERICAL CONVERGENCE CHECK on an
inscribed polyhedral approximation; it is NOT a certified continuum FEM bound.
Exact analytic spectral brackets and Gaussian/relative form bounds are
computed separately with rational arithmetic.
"""
from __future__ import annotations
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh

ROOT = Path(__file__).resolve().parent.parent


def disk_mesh(na: int = 8, inner_fraction: float = 0.5):
    assert na >= 6
    yz = [(0., 0.)]
    for radius in (inner_fraction, 1.):
        yz.extend((radius * math.cos(2 * math.pi * j / na),
                   radius * math.sin(2 * math.pi * j / na)) for j in range(na))
    triangles = []
    for j in range(na):
        jp = (j+1) % na
        triangles.append((0, 1+j, 1+jp))
        ni, nj, oi, oj = 1+j, 1+jp, 1+na+j, 1+na+jp
        triangles.extend(((ni, oi, oj), (ni, oj, nj)))
    internal_count = 1 + na
    return np.array(yz, dtype=float), triangles, internal_count


def element_matrices(x: np.ndarray, lam: float, mu: float, rho: float):
    xyz_delta = x[1:] - x[0]
    vol = abs(float(np.linalg.det(xyz_delta))) / 6
    if vol <= 1.e-15:
        raise AssertionError(f'degenerate tetrahedron: {vol}')
    A = np.concatenate((np.ones((4,1)), x), axis=1)
    grad = np.linalg.inv(A)[1:, :].T  # shape (4,3)
    B = np.zeros((6, 12))
    for j in range(4):
        gx, gy, gz = grad[j]
        q = 3*j
        B[0,q] = gx
        B[1,q+1] = gy
        B[2,q+2] = gz
        B[3,q] = gy; B[3,q+1] = gx   # engineering gamma_xy
        B[4,q+1] = gz; B[4,q+2] = gy # engineering gamma_yz
        B[5,q] = gz; B[5,q+2] = gx   # engineering gamma_zx
    C = np.diag([2*mu + lam]*3 + [mu]*3)
    for j in range(3):
        for k in range(3):
            if j != k:
                C[j,k] = lam
    Ke = vol * (B.T @ C @ B)
    Me = np.kron((np.ones((4,4)) + np.eye(4)) * (rho*vol/20.), np.eye(3))
    return Ke, Me, vol


def assemble(nphi: int, npsi: int, parity: int, radius: float = 2., tube: float = 0.5,
             lam: float = 1.e9, mu: float = 1.e9, rho: float = 1000.):
    yz, tri, n_interior = disk_mesh(npsi)
    ndisk = len(yz)
    nvar = nphi*n_interior*3
    # theta=nphi is a duplicate of theta=0, with parity sign in unknown DOF.
    coords = np.empty(((nphi+1)*ndisk,3), float)
    for k in range(nphi+1):
        theta = 2*math.pi*k/nphi
        c,s = math.cos(theta), math.sin(theta)
        for j,(sr,zr) in enumerate(yz):
            r=radius+tube*sr
            coords[k*ndisk+j] = (r*c,r*s,tube*zr)
    ii=[]; jj=[]; kd=[]; md=[]
    total_volume=0.
    n_tetra=0
    for k in range(nphi):
        for (a,b,c) in tri:
            a,b,c = sorted((a,b,c))
            tets=((a,b,c,c+ndisk),
                  (a,b,b+ndisk,c+ndisk),
                  (a,a+ndisk,b+ndisk,c+ndisk))
            for tet in tets:
                local_ids=[k*ndisk+j for j in tet]
                x=coords[local_ids]
                Ke,Me,vol=element_matrices(x,lam,mu,rho)
                total_volume+=vol
                n_tetra+=1
                indices=[]
                signs=[]
                for oldid in local_ids:
                    kk,dd=divmod(oldid,ndisk)
                    if dd>=n_interior:
                        indices.extend((-1,-1,-1))
                        signs.extend((0,0,0))
                    else:
                        kk_mod=kk%nphi
                        nd=3*(kk_mod*n_interior+dd)
                        indices.extend((nd,nd+1,nd+2))
                        signs.extend((parity if kk==nphi else 1,)*3)
                for p in range(12):
                    ip=indices[p]
                    if ip < 0: continue
                    sp=signs[p]
                    for q in range(12):
                        iq=indices[q]
                        if iq < 0: continue
                        fac=sp*signs[q]
                        ii.append(ip); jj.append(iq)
                        kd.append(fac*Ke[p,q]); md.append(fac*Me[p,q])
    K=coo_matrix((kd,(ii,jj)),shape=(nvar,nvar)).tocsr()
    M=coo_matrix((md,(ii,jj)),shape=(nvar,nvar)).tocsr()
    return K,M,{'degrees_of_freedom':nvar,'tetrahedra':n_tetra,
                'polyhedral_volume_m3':total_volume,'outer_radius_m':radius+tube}


def analytic_certificate():
    R=Fraction(2); a=Fraction(1,2); mu=Fraction(10**9); lam=Fraction(10**9)
    rho=Fraction(1000)
    lower=mu/(4*rho*(R+a)**2)
    upper=3*(lam+3*mu)/(rho*a*a) + mu/(4*rho*R*(R-a))
    # relative stiffness random perturbation of SPD log-Gaussian form:
    # ||H_j||<=1/12, alpha=1/500, |Z_j|<=5 for j=1,...,12.
    # exponential gives exp(-.01)>=.99, exp(.01)-1 < 1/99.
    gaussian_lower = Fraction(99,100)*lower
    parity_mix_upper=Fraction(1,98)
    prob_lower=1-24*math.exp(-12.5)
    assert lower==40000
    assert upper==Fraction(144250000,3)  # 48,083,333.33...
    assert gaussian_lower==39600
    assert prob_lower>0.9999
    return {'R_m':'2','a_m':'1/2','lambda_Pa':'1000000000','mu_Pa':'1000000000',
            'rho_kg_m3':'1000','odd_sector_continuum_lower_s_minus2':str(lower),
            'odd_sector_continuum_upper_s_minus2':str(upper),
            'gaussian_event_lower_probability':prob_lower,
            'gaussian_event_bound_exact':'1-24 exp(-25/2)',
            'gaussian_event_min_spectral_lower_s_minus2':str(gaussian_lower),
            'gaussian_event_cross_parity_resolvent_relative_upper':str(parity_mix_upper),
            'modes':'3-D isotropic Navier elasticity with R2 real flat channel bundle; clamped lateral wall',
            'scope':'analytical continuum theorem, independent of tetrahedral approximation'}


def run(refine='small'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    results={'analytic_certificate':analytic_certificate(), 'fem':[]}
    levels=[(12,8),(16,12),(20,12)] if refine=='full' else [(12,8),(16,12)]
    for nphi,npsi in levels:
        vals={}
        info=None
        for sector,name in ((+1,'even'),(-1,'odd')):
            K,M,info=assemble(nphi,npsi,sector)
            checkK=(K-K.T).data
            checkM=(M-M.T).data
            assert max(np.abs(checkK),default=0.)<1.e-4
            assert max(np.abs(checkM),default=0.)<1.e-8
            eigval,vec=eigsh(K,k=3,M=M,sigma=0.,which='LM',tol=1.e-9)
            eigval=np.sort(eigval)
            assert np.all(eigval > 0.)
            j=np.argmin(eigval)
            # generalized eigenvalue residual is normalized by stiffness scale
            u=vec[:,j]
            resid=np.linalg.norm(K@u-eigval[j]*M@u)/(np.linalg.norm(K@u)+1.e-50)
            assert resid<1.e-7, resid
            vals[name]={'lowest_three_s_minus2':eigval.tolist(),
                        'lowest_eigen_rel_residual':float(resid)}
        vals.update(info)
        vals['nphi']=nphi; vals['npsi']=npsi
        vals['twist_difference_lowest_s_minus2']=(vals['odd']['lowest_three_s_minus2'][0]-
                                                  vals['even']['lowest_three_s_minus2'][0])
        results['fem'].append(vals)

    fig,axs=plt.subplots(1,2,figsize=(11.2,4.0))
    x=[v['degrees_of_freedom'] for v in results['fem']]
    axs[0].plot(x,[v['even']['lowest_three_s_minus2'][0]/1e6 for v in results['fem']],'-o',label='Periodic (+)')
    axs[0].plot(x,[v['odd']['lowest_three_s_minus2'][0]/1e6 for v in results['fem']],'-s',label='Möbius odd (-)')
    axs[0].set_xlabel('Free vector degrees of freedom / sector')
    axs[0].set_ylabel(r'Lowest FEM $\omega^2$ (10$^6$ s$^{-2}$)')
    axs[0].set_title('Euclidean curved torus: vector elasticity')
    axs[0].legend()
    axs[0].grid(alpha=.3)
    axs[1].plot(x,[v['twist_difference_lowest_s_minus2']/1e3 for v in results['fem']],'-o')
    axs[1].axhline(0,linestyle='--',linewidth=.8)
    axs[1].set_xlabel('Free vector degrees of freedom / sector')
    axs[1].set_ylabel(r'FEM odd-even shift (10$^3$ s$^{-2}$)')
    axs[1].set_title('Mesh-dependent parity splitting (numerical only)')
    axs[1].grid(alpha=.3)
    fig.tight_layout()
    figfile=ROOT/'figures'/'fig11_r5_curved_torus_fem.pdf'
    fig.savefig(figfile,bbox_inches='tight')
    plt.close(fig)
    resultfile=ROOT/'results'/'r5_curved_torus.json'
    resultfile.write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(results,indent=2))
    return results


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--refine',choices=('small','full'),default='small')
    opt=ap.parse_args()
    run(opt.refine)
