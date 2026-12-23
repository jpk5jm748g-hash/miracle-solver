#!/usr/bin/env python3
"""R11: reproducible exact small-block tests and strong-disorder FMM constants.
The deterministic FMM argument is in the accompanying manuscript; finite
numeric tests only verify the lattice/Schur algebra and Gaussian integrals.
Natural units: t=a=hbar=e=1. No finite experiment proves infinite localization.
"""
from pathlib import Path
import json, csv, math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data'; FIG=ROOT/'figures'; DATA.mkdir(exist_ok=True); FIG.mkdir(exist_ok=True)
SX=np.array([[0,1],[1,0]],complex)
SY=np.array([[0,-1j],[1j,0]],complex)
SZ=np.diag([1.,-1.]).astype(complex)
TX=(SZ-1j*SX)/2.; TY=(SZ-1j*SY)/2.; TZ=SZ/2.
B=1+4/math.sqrt(2*math.pi)
S=4+math.sqrt(2.)
C=2*B*S
CRITICAL=C*C

def build_open(Lx,Ly,Lz,v,beta=math.pi/2):
    n=Lx*Ly*Lz
    H=np.zeros((2*n,2*n),dtype=complex)
    def ind(x,y,z):return x+Lx*(y+Ly*z)
    for z in range(Lz):
        for y in range(Ly):
            for x in range(Lx):
                i=2*ind(x,y,z)
                H[i:i+2,i:i+2]=-2*SZ+v[ind(x,y,z)]*np.eye(2)
                for dx,dy,dz,T,phase in [(1,0,0,TX,0),(0,1,0,TY,beta*x),(0,0,1,TZ,0)]:
                    if x+dx>=Lx or y+dy>=Ly or z+dz>=Lz:continue
                    j=2*ind(x+dx,y+dy,z+dz)
                    A=np.exp(1j*phase)*T
                    H[i:i+2,j:j+2]+=A
                    H[j:j+2,i:i+2]+=A.conj().T
    return H

def integral_half(a):
    # The Gaussian is standard normal. Integrate on both sides of the pole.
    norm=1/math.sqrt(2*math.pi)
    fn=lambda y: math.exp(-.5*(y+a)**2)/math.sqrt(y)*norm
    p=quad(fn,0,np.inf,epsabs=1e-11,limit=200)[0]
    m=quad(lambda y:math.exp(-.5*(a-y)**2)/math.sqrt(y)*norm,0,np.inf,epsabs=1e-11,limit=200)[0]
    return p+m

def schur_test(shape,sigma,seed):
    Lx,Ly,Lz=shape
    rng=np.random.default_rng(seed)
    v=rng.normal(0,sigma,Lx*Ly*Lz)
    H=build_open(*shape,v)
    E=.371; H0=H-E*np.eye(len(H))
    x=0; y=1+(Lx if Lx>1 else 0)
    if y>=Lx*Ly*Lz:y=Lx*Ly*Lz-1
    # no pseudospectrum setting: resolvent is real-energy, finite Hermitian.
    keep=np.arange(2,len(H))
    Q=H0[np.ix_(keep,keep)]
    qinv=np.linalg.inv(Q)
    C=H0[:2,:2] - H0[:2,2:]@qinv@H0[2:,:2]
    direct=np.linalg.inv(H0)[:2,:2]
    schur=np.linalg.inv(C)
    error=float(np.linalg.norm(direct-schur)/max(np.linalg.norm(direct),1e-25))
    # Schur A_x(E) has to be Hermitian; it is independent of the onsite v_x.
    hermit=float(np.linalg.norm(C-C.conj().T))
    Hother=H.copy();Hother[:2,:2]+=17.0*np.eye(2)
    Hother0=Hother-E*np.eye(len(H));CC=Hother0[:2,:2]-Hother0[:2,2:]@qinv@Hother0[2:,:2]
    onsite_ind=float(np.linalg.norm((CC-C)-17*np.eye(2)))
    # exact offsite row identity of the deleted-site resolvent
    yj=2*y
    rhs=-schur@H0[:2,2:]@qinv[:,yj-2:yj]
    lhs=np.linalg.inv(H0)[:2,yj:yj+2]
    rowerr=float(np.linalg.norm(lhs-rhs)/max(np.linalg.norm(lhs),1e-25))
    assert max(error,hermit,onsite_ind,rowerr)<2e-8,(error,hermit,onsite_ind,rowerr)
    e,U=eigh(H)
    weights=np.abs(U.reshape(Lx*Ly*Lz,2,-1)).sum(axis=1)
    Qefc=weights@weights.T
    qoff=Qefc-np.diag(np.diag(Qefc))
    return {'shape':'x'.join(map(str,shape)),'sigma':sigma,'seed':seed,
            'schur_relative_error':error,'Schur_hermiticity_error':hermit,
            'onsite_additive_shift_error':onsite_ind,'deleted_site_row_error':rowerr,
            'sample_EFC_average_offdiagonal':float(np.mean(qoff[qoff>0])) if np.any(qoff>0) else 0.,
            'sample_EFC_max_offdiagonal':float(np.max(qoff))}

def main():
    sigma0=3200.0
    assert abs(np.linalg.norm(TX,2)-1)<1e-14
    assert abs(np.linalg.norm(TY,2)-1)<1e-14
    assert abs(np.linalg.norm(TZ,2)-.5)<1e-14
    assert abs(S-(4*np.linalg.norm(TX,2)**.5+2*np.linalg.norm(TZ,2)**.5))<1e-14
    kappa=C/math.sqrt(sigma0)
    assert kappa<.5
    shifts=[0.,.5,1.,3.,7.,15.]
    ints=[{'shift_in_sigma_units':x,'gaussian_inverse_sqrt_moment':integral_half(x)} for x in shifts]
    assert all(x['gaussian_inverse_sqrt_moment']<=B+1e-8 for x in ints)
    cases=[((3,3,3),sigma0,113),((4,3,3),sigma0,114),((3,4,3),4000,115),((3,3,4),5000,116)]
    rows=[schur_test(*c) for c in cases]
    sigmas=np.geomspace(200,20000,160)
    fig,ax=plt.subplots(figsize=(7.6,4.6))
    ax.plot(sigmas,C/np.sqrt(sigmas),label=r'$\lambda(\sigma)=2B_{1/2}(4+\sqrt{2})\sqrt{t/\sigma}$')
    ax.axhline(1,color='k',linewidth=1,linestyle='--',label='fractional-moment contraction threshold')
    ax.axvline(CRITICAL,color='gray',linewidth=1,linestyle=':',label=rf'$\sigma_c/t={CRITICAL:.3f}$')
    ax.scatter([sigma0],[kappa],marker='o',s=35,zorder=3,label=rf'certified $\sigma/t={sigma0:g}$')
    ax.set_xscale('log');ax.set_xlabel(r'Gaussian site standard deviation $\sigma/t$')
    ax.set_ylabel(r'explicit block fractional-moment contraction $\lambda$')
    ax.set_ylim(0,2.2);ax.grid(alpha=.25);ax.legend(fontsize=8)
    ax.set_title('R11: exact two-orbital Weyl hopping; sufficient strong-disorder regime')
    fig.tight_layout();fig.savefig(FIG/'r11_strong_disorder_threshold.png',dpi=170);plt.close(fig)
    out={'scope':'analytic Gaussian integral + exact finite Hermitian Schur and resolvent row identities',
         'sigma_critical_over_t':CRITICAL,'certified_sigma_over_t':sigma0,
         'B_half':B,'sum_hopping_s_half':S,'kappa_at_sigma_3200':kappa,
         'fractional_moment_bound': 'E ||G_Lambda(u,v;E+i0)||^(1/2) <= 2*B_half/sqrt(sigma) * kappa^(graph_distance)',
         'moment_shift_test':ints,'exact_matrix_cases':rows,
         'source':'Same two-orbital Weyl t matrices and beta=pi/2 open Peierls restriction as R10',
         'provenance':'No finite-size numerical test is treated as proof of infinite-volume EFC; proof uses standard fractional-moment-to-EFC theorem'}
    (DATA/'r11_verification.json').write_text(json.dumps(out,indent=2)+'\n')
    with (DATA/'r11_exact_schur.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    print('R11 analytical constants',CRITICAL,kappa)
    print('R11 Gaussian integral',ints)
    print('R11 finite Hermitian Schur/row identity PASS',len(rows))
if __name__=='__main__':main()
