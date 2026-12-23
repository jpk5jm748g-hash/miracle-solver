#!/usr/bin/env python3
"""R10: original Peierls Weyl lattice on open 3D magnetic boxes.
Certifies exact position-commutator, interband optical-mass quadratic bound,
zero isothermal curvature, the integrated Abel estimate, and spectral f-sum.
Natural units: hopping t = a = hbar = e = 1. Strong-disorder EFC bound
is a *theorem hypothesis*, not something claimed to follow from small matrices.
"""
from pathlib import Path
import json,csv
import numpy as np
from scipy.linalg import eigh
from scipy.special import expit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data';FIG=ROOT/'figures'
DATA.mkdir(exist_ok=True);FIG.mkdir(exist_ok=True)
SX=np.array([[0,1],[1,0]],complex)
SY=np.array([[0,-1j],[1j,0]],complex)
SZ=np.diag([1.,-1.]).astype(complex)
TX=(SZ-1j*SX)/2
TY=(SZ-1j*SY)/2
TZ=SZ/2

def build_open(Lx,Ly,Lz,v,beta=np.pi/2,phi=.31):
    """H=sum c_r^dagger T_j exp(i phase) c_{r+j}+h.c., no seam.
    Consistent with paper's original T matrices, magnetic y hop exp(i beta*x).
    """
    N=Lx*Ly*Lz
    assert v.shape==(N,)
    d=2*N
    H=np.zeros((d,d),complex);K=np.zeros_like(H);D=np.zeros_like(H)
    zdiag=np.zeros(d)
    index=lambda x,y,z: x+Lx*(y+Ly*z)
    for z in range(Lz):
        for y in range(Ly):
            for x in range(Lx):
                site=index(x,y,z);i=2*site
                zdiag[i:i+2]=z
                H[i:i+2,i:i+2]=-2*SZ+v[site]*np.eye(2)
                for dx,dy,dz,T,phase in [(1,0,0,TX,0.),(0,1,0,TY,beta*x),(0,0,1,TZ,phi)]:
                    xx,yy,zz=x+dx,y+dy,z+dz
                    if xx>=Lx or yy>=Ly or zz>=Lz:continue
                    j=2*index(xx,yy,zz)
                    bond=T*np.exp(1j*phase)
                    H[i:i+2,j:j+2]+=bond
                    H[j:j+2,i:i+2]+=bond.conj().T
                    if dz:
                        K[i:i+2,j:j+2]+=1j*bond
                        K[j:j+2,i:i+2]+=-1j*bond.conj().T
                        D[i:i+2,j:j+2]+=-bond
                        D[j:j+2,i:i+2]+=-bond.conj().T
    for A in [H,K,D]:assert np.linalg.norm(A-A.conj().T)<1e-12
    Z=np.diag(zdiag)
    return H,K,D,Z

def report_case(Lx,Ly,Lz,sigma,seed,tau=.3):
    rng=np.random.default_rng(seed)
    N=Lx*Ly*Lz;v=rng.normal(0,sigma,N)
    H,K,D,Z=build_open(Lx,Ly,Lz,v)
    C=1j*(H@Z-Z@H)
    comm_error=float(np.linalg.norm(K-C)/max(1,np.linalg.norm(K)))
    assert comm_error<1e-13,comm_error
    # Independent full-spectrum gauge equivalence and Peierls derivative.
    H0,_,_,_=build_open(Lx,Ly,Lz,v,phi=0.)
    uu=np.exp(-1j*.31*np.diag(Z))
    gauge_err=float(np.linalg.norm(H-uu[:,None]*H0*uu[None,:].conj())/max(1.,np.linalg.norm(H)))
    assert gauge_err<1e-13
    eps=1e-5
    Hp,_,_,_=build_open(Lx,Ly,Lz,v,phi=.31+eps)
    Hm,_,_,_=build_open(Lx,Ly,Lz,v,phi=.31-eps)
    deriv_err=float(np.linalg.norm((Hp-Hm)/(2*eps)-K)/max(1.,np.linalg.norm(K)))
    assert deriv_err<1e-9
    e,U=eigh(H,check_finite=False)
    f=expit(-e/tau)
    qdiff=e[None,:]-e[:,None]
    fdelta=f[:,None]-f[None,:]
    q=np.zeros((len(e),len(e)))
    mask=np.abs(qdiff)>1e-10
    q[mask]=fdelta[mask]/qdiff[mask]
    avg=expit(-.5*(e[:,None]+e[None,:])/tau)
    q[~mask]=(avg*(1-avg)/tau)[~mask]
    q=np.maximum(q,0)
    km=U.conj().T@K@U
    zm=U.conj().T@Z@U
    energy_comm_rel=float(np.linalg.norm(km - 1j*(e[:,None]-e[None,:])*zm)/max(1,np.linalg.norm(km)))
    assert energy_comm_rel<1e-12
    weight=.5*q*np.abs(km)**2/N
    nu=np.abs(qdiff)
    mu0=float(np.sum(weight[~mask]))
    W=float(np.sum(weight))
    assert mu0<1e-10
    # variance per eigenstate, averaged over all 2N one-particle eigenvectors
    dz=np.real(np.diag(zm))
    v_state=np.maximum(0,(np.abs(U)**2).T@(np.diag(Z)**2)-dz**2)
    Mvar=float(np.sum(v_state)/N)
    Cbound=Mvar/(8*tau) # c_A = hbar = a = 1; i.e. mu([0,r]) <= Cbound*r*r
    off=mask
    radii=[.12,.25,.5,1.0,2.0]
    row={'size':f'{Lx}x{Ly}x{Lz}','sites':N,'orbitals':2*N,'sigma':sigma,'tau':tau,'seed':seed,
         'K_position_commutator_error':comm_error,'open_gauge_unitary_error':gauge_err,'Peierls_derivative_error':deriv_err,'K_eigenbasis_energy_commutator_error':energy_comm_rel,
         'zero_frequency_optical_mass':mu0,'optical_total_mass':W,
         'mean_eigenstate_position_variance':Mvar,'quadratic_Cbound':Cbound}
    for rr in radii:
        observed=float(weight[nu<=rr].sum())
        bound=Cbound*rr*rr
        assert observed<=bound+2e-12,(rr,observed,bound)
        row['mu_cdf_at_'+str(rr)]=observed
        row['quadratic_bound_at_'+str(rr)]=bound
    # Open box has exactly Omega'' = 0, so mu mass = contact /2.
    contact=float(np.real(np.sum(f*np.diag(U.conj().T@D@U)))/N)
    row['half_contact_minus_mass']=contact/2-W
    assert abs(row['half_contact_minus_mass'])<1e-10
    # At every finite eta: A = 2 integral eta/(nu²+eta²) dmu, and finite r0 bound.
    eta_grid=np.geomspace(.002,1.0,55)
    r0=1.
    vals=[];envelopes=[]
    for eta in eta_grid:
        A=float(np.sum(2*weight*eta/(nu**2+eta**2)))
        rhs=2*Cbound*eta*np.log1p((r0/eta)**2)+2*W*eta/(r0*r0)
        assert A <=rhs+1e-11,(eta,A,rhs)
        vals.append(A);envelopes.append(rhs)
    row['max_Abel_envelope_violation']=float(max(np.array(vals)-np.array(envelopes)))
    row['Abel_at_eta_0p1']=float(np.interp(.1,eta_grid,vals))
    row['envelope_at_eta_0p1']=float(np.interp(.1,eta_grid,envelopes))
    return row, np.array(eta_grid), np.array(vals), np.array(envelopes)

def main():
    cases=[(3,3,4,0.0,101),(3,3,4,2.0,102),(3,3,4,8.0,103),
           (4,3,4,4.0,104),(4,3,4,12.0,105),
           (4,4,4,15.0,106)]
    rows=[];curves=[]
    for Lx,Ly,Lz,sigma,seed in cases:
        row,eta,vals,envelopes=report_case(Lx,Ly,Lz,sigma,seed)
        rows.append(row)
        curves.append((sigma,eta,vals,envelopes))
        print('R10',row['size'],'sigma=',sigma,'M_var=',round(row['mean_eigenstate_position_variance'],6),'PASS',flush=True)
    fig,ax=plt.subplots(figsize=(7.5,4.5))
    for sigma,eta,vals,envelope in curves[1:5]:
        ax.plot(eta,vals,label=f'$\\sigma/t={sigma:g}$')
    ax.set_xscale('log');ax.set_xlabel('Imaginary-axis regulator $\\eta$ ($t/\\hbar$)')
    ax.set_ylabel('Exact open-box positive Abel response (natural units)')
    ax.set_title('Microscopic current--position identity: 3D Weyl lattice')
    ax.legend(fontsize=9);ax.grid(alpha=.2);fig.tight_layout()
    fig.savefig(FIG/'r10_open_box_abel.png',dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.5,4.5))
    sigmas=[x['sigma'] for x in rows]
    vars=[x['mean_eigenstate_position_variance'] for x in rows]
    ax.scatter(sigmas,vars)
    for x,y in zip(sigmas,vars):ax.annotate(f'{x:g}',(x,y),xytext=(3,3),textcoords='offset points')
    ax.set_xlabel('Sitewise Gaussian standard deviation $\\sigma/t$')
    ax.set_ylabel('Mean longitudinal eigenstate variance per site')
    ax.set_title('Finite open-box localization diagnostic; no infinite-size inference')
    ax.grid(alpha=.2);fig.tight_layout()
    fig.savefig(FIG/'r10_eigenstate_spread.png',dpi=160);plt.close(fig)
    with (DATA/'r10_localized_dc_cases.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
    result={'scope':'exact finite-open-box identities; infinite dc=0 conditional on uniform expected eigenfunction-correlator exponential decay',
            'geometry':'original two-orbital Weyl Peierls H on open 3D boxes, flux pi/2 in each xy plaquette',
            'units':'e=a=hbar=t_hop=1','cases':rows,
            'checks':{'systems':len(rows),'commutators':2*len(rows),'open_gauge':len(rows),'peierls_derivative':len(rows),'quadratic_mass':5*len(rows),'abel_envelopes':55*len(rows),'f_sums':len(rows)},
            'note':'No numerical finite-size observation is used to claim a 3D Anderson localization threshold.'}
    (DATA/'r10_verification.json').write_text(json.dumps(result,indent=2))
    print('R10 all exact finite matrix checks PASS')
if __name__=='__main__':main()
