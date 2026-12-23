#!/usr/bin/env python3
"""Exact Peierls-magnetic lattice Gaussian quasimodes & true Gaussian perturbations.

All t=a=hbar=1 in the numerical implementation.  Analytical derivation is
in paper.tex, Section 'Uniform orbital magnetic field'.  The code never
infers an exact Landau eigenvalue or DC anomaly from a quasimode.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
from scipy.sparse import lil_matrix, csc_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import eigh

SX=np.array([[0,1],[1,0]],complex)
SY=np.array([[0,-1j],[1j,0]],complex)
SZ=np.diag([1,-1]).astype(complex)
TX=(SZ-1j*SX)/2


def normalized_gaussian(beta, xs, center=0.0):
    z=np.exp(-0.5*beta*(xs-center)**2)
    return z/np.linalg.norm(z)


def exact_infinite_residual(beta, center=0.0, cut_sigma=12):
    radius=int(np.ceil(max(abs(center), 0)+cut_sigma/np.sqrt(beta)))+2
    x=np.arange(-radius,radius+1,dtype=float)
    f=normalized_gaussian(beta,x,center)
    u=beta*(x-center)
    upper=np.sin(u)-np.exp(-beta/2)*np.sinh(u)
    lower=np.exp(-beta/2)*np.cosh(u)+np.cos(u)-2+beta/2
    r=np.linalg.norm(f*np.sqrt(upper**2+lower**2))
    return float(r), float(np.linalg.norm(f*upper)), float(np.linalg.norm(f*lower))


def finite_peierls_h(beta,xs,ky,kz):
    # x-open, y-periodic; precisely the ky Bloch fiber of a uniform B field.
    n=len(xs)
    h=np.zeros((2*n,2*n),complex)
    for i,x in enumerate(xs):
        u=ky+beta*x
        h[2*i:2*i+2,2*i:2*i+2] += (np.cos(kz)-2+np.cos(u))*SZ+np.sin(u)*SY
        if i<n-1:
            h[2*i:2*i+2,2*i+2:2*i+4]+=TX
            h[2*i+2:2*i+4,2*i:2*i+2]+=TX.conj().T
    assert np.linalg.norm(h-h.conj().T) < 1e-12
    return h


def gaussian_state(beta,xs,center=0.0):
    f=normalized_gaussian(beta,xs.astype(float),center)
    psi=np.zeros(2*len(xs),complex)
    psi[1::2]=f
    return psi


def finite_certificate(beta,cut=9.0,ky=0.,kz=-np.pi/2,center=None,compute_eig=True):
    if center is None: center=-ky/beta
    radius=int(np.ceil(cut/np.sqrt(beta)))
    xs=np.arange(int(np.floor(center))-radius,int(np.floor(center))+radius+1)
    H=finite_peierls_h(beta,xs,ky,kz)
    psi=gaussian_state(beta,xs,center)
    E=-np.cos(kz)+beta/2
    residual=float(np.linalg.norm(H @ psi-E*psi))
    infinite,upper,lower=exact_infinite_residual(beta,center=center)
    # By compression and the dropped x-neighbor terms, the finite residual is bounded.
    # Note normalization after restricting the full Gaussian.
    Zfinite=float(np.sum(np.exp(-beta*(xs-center)**2)))
    zfull=float(np.sum(np.exp(-beta*(np.arange(-int(np.ceil(15/np.sqrt(beta)+abs(center))),int(np.ceil(15/np.sqrt(beta)+abs(center)))+1)-center)**2)))
    boundary=(np.exp(-beta*(xs[0]-1-center)**2)+np.exp(-beta*(xs[-1]+1-center)**2))**.5/Zfinite**.5
    bound=infinite*(zfull/Zfinite)**.5+boundary
    assert residual <=bound+1e-10, (beta,residual,bound)
    result={'beta':float(beta),'nx':int(len(xs)),'kz':float(kz),'E_trial':float(E),
            'residual':residual,'bound':float(bound),'infinite_exact_residual':infinite,
            'r_upper':upper,'r_lower':lower,'normalization_Z':Zfinite,
            'spectrum_dist_upper':residual}
    if compute_eig:
        w,v=eigh(H)
        i=int(np.argmin(abs(w-E)))
        dist=float(abs(w[i]-E))
        assert dist <=residual+1e-10,(dist,residual)
        j=int(np.argmax(abs(v.conj().T@psi)**2))
        result.update({'nearest_eigenvalue':float(w[i]),'distance_to_spectrum':dist,
                       'best_overlap_eigenvalue':float(w[j]),
                       'best_overlap_weight':float(abs(np.vdot(psi,v[:,j]))**2)})
    return result, xs, psi


def gaussian_disorder_certificate(beta, xs, psi, ly=24, sigma=0.015, delta=0.001,seed=20261112):
    # Columnar in z but iid in x,y, UNBOUNDED genuine Gaussian marginal.
    # Compare weighted chi-square certificate with realized norm ||V psi||.
    wx=abs(psi[1::2])**2
    weights=np.repeat(wx[:,None]/ly,ly,axis=1)
    assert abs(np.sum(weights)-1)<1e-12
    rng=np.random.default_rng(seed)
    xi=rng.standard_normal((len(xs),ly))
    magnitude=float(sigma*np.sqrt(np.sum(weights*xi**2)))
    L=float(np.log(1/delta))
    wt2=float(np.sum(weights**2))
    wt_inf=float(np.max(weights))
    bound=float(sigma*np.sqrt(1+2*np.sqrt(wt2*L)+2*wt_inf*L))
    # Direct full-2D cylinder matvec, including the y-breaking scalar disorder:
    kz=-np.pi/2
    H0=finite_peierls_h(beta,xs,0.,kz)
    E=-np.cos(kz)+beta/2
    clean_resid=(H0@psi-E*psi).reshape((len(xs),2))
    full_resid=np.broadcast_to(clean_resid[:,None,:]/np.sqrt(ly),(len(xs),ly,2)).copy()
    full_resid[:,:,1] += sigma*xi*psi[1::2,None]/np.sqrt(ly)
    joint_resid=float(np.linalg.norm(full_resid))
    original_resid=float(np.linalg.norm(clean_resid))
    assert joint_resid <= original_resid + magnitude +1e-12
    assert joint_resid <= original_resid + bound +1e-12
    # Probability >= 1-delta, not a statement that a particular draw must pass.
    return {'sigma':sigma,'delta':delta,'seed':seed,'ly':ly,
            'realized_full_cylinder_residual':joint_resid,
            'certified_joint_residual_bound':original_resid+bound,
            'realized_gaussian_norm':magnitude,
            'certified_probabilistic_norm_bound':bound,'realization_within_bound':bool(magnitude<=bound),
            'weight_l2':np.sqrt(wt2),'weight_linfty':wt_inf}


def plotting(out, data, disp):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.labelsize':10,'figure.figsize':(6.2,4.1)})
    v=np.array([[d['beta'],d['residual'],d['infinite_exact_residual']] for d in data])
    fig,ax=plt.subplots()
    ax.loglog(v[:,0],v[:,1],'o-',label='Finite Peierls-lattice residual')
    ax.loglog(v[:,0],v[:,2],'s--',label='Infinite-cylinder exact residual')
    ax.loglog(v[:,0],v[:,0]**1.5/np.sqrt(12),'k:',label=r'$\beta^{3/2}/\sqrt{12}$ asymptote')
    ax.set(xlabel=r'Flux per plaquette $\beta=eBa^2/\hbar$',ylabel=r'$\|(H_\beta-E_\beta)\psi_\beta\|/t$',title='Actual magnetic Peierls hopping: lattice/LL matching')
    ax.legend(fontsize=8);fig.tight_layout();fig.savefig(out/'figures'/'magnetic_quasimode_residual.png',dpi=190);plt.close(fig)
    fig,ax=plt.subplots()
    z=np.array([d['kz'] for d in disp]);pred=np.array([d['E_trial'] for d in disp]);spec=np.array([d['nearest_eigenvalue'] for d in disp]);res=np.array([d['residual'] for d in disp]);
    ax.plot(z/np.pi,pred,label='Peierls Gaussian quasimode energy',lw=2)
    ax.plot(z/np.pi,spec,'o',markersize=3,label='Nearest exact finite-cylinder eigenvalue')
    ax.fill_between(z/np.pi,pred-res,pred+res,color='gray',alpha=.22,label='Certified spectral enclosure')
    ax.axhline(0,color='.6',lw=.6)
    ax.set(xlabel=r'$q_z/\pi$',ylabel=r'$E/t$',title='Nonzero-B lattice spectrum vs certified enclosure')
    ax.legend(fontsize=7.7);fig.tight_layout();fig.savefig(out/'figures'/'magnetic_spectral_enclosure.png',dpi=190);plt.close(fig)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--out',default=str(Path(__file__).resolve().parent.parent))
    args=p.parse_args(); out=Path(args.out)
    (out/'data').mkdir(exist_ok=True,parents=True);(out/'figures').mkdir(exist_ok=True,parents=True)
    betas=[0.012,0.02,0.035,0.055,0.08,0.12,0.18]
    result=[]
    for b in betas:
        sample,xs,psi=finite_certificate(b,cut=9,compute_eig=True)
        result.append(sample)
        assert sample['residual']<0.04
        print(f"beta={b:.4f}, residual={sample['residual']:.9g}, specdist={sample['distance_to_spectrum']:.9g}, theory={b**1.5/(12**.5):.9g}")
    # Nonzero physical transverse quasi-momentum, shifted Gaussian center.
    ky=2*np.pi/24
    shifted,_,_=finite_certificate(0.055,cut=9,ky=ky,kz=-np.pi/2,compute_eig=True)
    assert shifted['residual'] <= shifted['bound']+1e-12
    rr, xs,psi = finite_certificate(0.055,cut=9,compute_eig=False)
    gaussian=gaussian_disorder_certificate(0.055,xs,psi,ly=24,sigma=0.015)
    assert gaussian['realization_within_bound'],gaussian
    dispersion=[]
    for z in np.linspace(-0.67*np.pi,-0.33*np.pi,21):
        d,_,_=finite_certificate(0.055,cut=8,ky=0,kz=float(z),compute_eig=True)
        dispersion.append(d)
    with open(out/'data'/'magnetic_quasimodes.csv','w',newline='') as f:
        keys=['beta','nx','kz','E_trial','residual','infinite_exact_residual','bound','nearest_eigenvalue','distance_to_spectrum','best_overlap_weight','r_upper','r_lower']
        w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');w.writeheader();w.writerows(result)
    with open(out/'data'/'magnetic_dispersion.csv','w',newline='') as f:
        keys=['kz','E_trial','residual','nearest_eigenvalue','distance_to_spectrum','best_overlap_weight']
        w=csv.DictWriter(f,fieldnames=keys,extrasaction='ignore');w.writeheader();w.writerows(dispersion)
    with open(out/'data'/'magnetic_gaussian.json','w') as f:json.dump(gaussian,f,indent=2)
    summary={'quasimode_betas':result,'shifted_center_nonzero_ky':shifted,'disorder_gaussian':gaussian,'dispersion':dispersion}
    with open(out/'data'/'magnetic_verification.json','w') as f:json.dump(summary,f,indent=2)
    plotting(out,result,dispersion)
    print('Gaussian:',json.dumps(gaussian,indent=2))
    print('All magnetic quasimode, finite Hamiltonian, and Gaussian-disorder certificates PASSED')

if __name__=='__main__':main()
