#!/usr/bin/env python3
"""R15 conserving exact-diagonalization benchmark.
Two distinguishable spins (N_up=N_down=1), 2x2x2 momentum torus,
engineered two-channel Möbius boundary holonomy, one Gaussian-profiled
optical phonon, screened repulsive electron pair energy, electron flux.
All electron-phonon correlations and electromagnetic derivatives arise
from *one* finite, number-conserving Hamiltonian. Not a bulk material or
spontaneously broken superconducting phase.
"""
import math, json, time
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.special import logsumexp
from scipy.constants import Boltzmann, elementary_charge

BASE=Path(__file__).resolve().parent.parent
KT=Boltzmann*300/elementary_charge
BETA=1/KT
SITES=[(x,y,z,a) for x in range(2) for y in range(2) for z in range(2) for a in range(2)]
L=len(SITES); INDEX={s:i for i,s in enumerate(SITES)}

# Gaussian charge-density wave (x antiperiodic) on T^3.
SIGMA=0.85
QPROFILE=np.array([(-1.)**x*math.exp(-.5*(y*y+z*z)/SIGMA**2) for x,y,z,a in SITES])

def one_body(flux,t=(.042,.027,.024)):
    """e phi=2pi Phi/(h/e); the boundary crossing in x swaps a -> 1-a."""
    h=np.zeros((L,L),complex)
    hp=np.zeros_like(h); hpp=np.zeros_like(h)
    for i,(x,y,z,a) in enumerate(SITES):
        edges=[((1-x,y,z,(1-a if x==1 else a)),t[0],bool(x==1)),
               ((x,1-y,z,a),t[1],False),((x,y,1-z,a),t[2],False)]
        for dest,amp,cross in edges:
            j=INDEX[dest];phase=np.exp(2j*np.pi*flux) if cross else 1.
            value=-amp*phase
            h[i,j]+=value;h[j,i]+=value.conjugate()
            if cross:
                dv=value*(2j*np.pi); ddv=value*(-4*np.pi*np.pi)
                hp[i,j]+=dv;hp[j,i]+=dv.conjugate()
                hpp[i,j]+=ddv;hpp[j,i]+=ddv.conjugate()
    return h,hp,hpp

def electron_model(flux):
    h,hp,hpp=one_body(flux)
    I=np.eye(L)
    bare=np.kron(h,I)+np.kron(I,h)
    dip=np.kron(hp,I)+np.kron(I,hp)
    ddip=np.kron(hpp,I)+np.kron(I,hpp)
    u=[]
    for i,ri in enumerate(SITES):
        for j,rj in enumerate(SITES):
            r2=sum((ri[coord]-rj[coord])**2 for coord in range(3))
            # Opposite-spin screened interaction; strongest on the same orbital.
            u.append(.070*(i==j)+.016*math.exp(-math.sqrt(r2)))
    bare+=np.diag(u)
    charge=(QPROFILE[:,None]+QPROFILE[None,:]).ravel()
    return bare,dip,ddip,charge

def matrices(flux,dim_ph=3,g=.055,omega=.112):
    he,j,jj,rho=electron_model(flux)
    n=np.arange(dim_ph)
    b=np.diag(np.sqrt(n[1:]),1)
    Q=b+b.T
    Ip=np.eye(dim_ph)
    Ie=np.eye(L*L)
    H=np.kron(he,Ip)+np.kron(Ie,np.diag(omega*(n+.5)))+g*np.kron(np.diag(rho),Q)
    return H,np.kron(j,Ip),np.kron(jj,Ip),np.kron(Ie,Q),np.kron(np.diag(rho),Ip)

def thermal(E):
    logp=-BETA*(E-E.min())
    p=np.exp(logp-logsumexp(logp))
    F=E.min()-KT*logsumexp(logp)
    return p,float(F)

def susceptibility(E,V,operator,p,nu):
    """Full thermal connected Lehmann response chi(i nu), finite dim."""
    M=V.conj().T@operator@V
    de=E[None,:]-E[:,None]
    dp=p[:,None]-p[None,:]
    gap=np.abs(de)
    a=np.zeros_like(de)
    regular=gap>1e-9
    if nu==0:
        a[regular]=dp[regular]/de[regular]
        a[~regular]=BETA*p[:,None].repeat(len(E),axis=1)[~regular]
        ans=float(np.sum(a*np.abs(M)**2).real)
        ans-=BETA*float(abs(np.dot(p,np.diag(M)))**2)
    else:
        a[regular]=dp[regular]*de[regular]/(de[regular]**2+nu**2)
        ans=float(np.sum(a*np.abs(M)**2).real)
    return ans

def curvature(E,V,H1,H2,p):
    # Exact thermodynamic identity from differentiating log Tr exp(-beta H(phi)) twice.
    diam=float(np.dot(p,np.sum(V.conj()*(H2@V),axis=0).real))
    para=susceptibility(E,V,H1,p,0.)
    return diam,para,diam-para

def run(dim_ph=3,g=.055,flux_step=.002,verbose=True):
    t0=time.perf_counter()
    H,J,JJ,Q,R=matrices(0,dim_ph,g)
    E,V=la.eigh(H,check_finite=False,driver='evr')
    p,F0=thermal(E)
    dia,para,stiff=curvature(E,V,J,JJ,p)
    rhs=[]
    for f in [-flux_step,flux_step]:
        Hj=matrices(f,dim_ph,g)[0]
        Ei=la.eigvalsh(Hj,check_finite=False,driver='evr')
        rhs.append(thermal(Ei)[1])
    fd=(rhs[0]+rhs[1]-2*F0)/flux_step**2
    nu=2*np.pi*KT
    Qresp=[susceptibility(E,V,Q,p,n) for n in (0.,nu,2*nu)]
    Rresp=[susceptibility(E,V,R,p,n) for n in (0.,nu,2*nu)]
    # Exact half-electron-flux period from charge-preserving channel sign gauge U_a=(-1)^a.
    # It is a *normal-state holonomy* identity, not an evidence of Cooper-pair h/2e flux.
    phase=np.diag([(-1.)**a for (x,y,z,a) in SITES])
    Ue=np.kron(phase,phase)
    Uh=np.kron(Ue,np.eye(dim_ph))
    test_phi=.137
    Hphi=matrices(test_phi,dim_ph,g)[0]
    Hhalf=matrices(test_phi+.5,dim_ph,g)[0]
    exact_half_period_operator_residual=float(np.max(np.abs(Hhalf-Uh@Hphi@Uh)))
    # Coupling-invariant uniform charge exactly 2 I in fixed canonical sector
    tot=np.eye(H.shape[0])*2
    ward=susceptibility(E,V,tot,p,nu)
    row={"Nx":2,"Ny":2,"Nz":2,"orbital_channels":2,"electron_sector":"one up and one down (canonical)",
      "Hilbert_dimension":len(E),"phonon_truncation":dim_ph,"T_K":300,"omega_eV":.112,
      "coupling_g_eV":g,"Gaussian_sigma_sites":SIGMA,"flux_step_h_over_e_units":flux_step,"half_electron_flux_unitary_residual_eV":exact_half_period_operator_residual,
      "free_energy_flux0_eV":F0,"flux_stiffness_exact_Kubo_eV":stiff,
      "flux_stiffness_finite_difference_eV":fd,"flux_fd_relative_difference":abs(fd-stiff)/max(1.,abs(stiff)),
      "diamagnetic_eV":dia,"paramagnetic_susceptibility_eV":para,
      "phonon_Q_susceptibility_bosonic_0_nu_2nu_eV_inv":Qresp,
      "Gaussian_density_susceptibility_bosonic_0_nu_2nu_eV_inv":Rresp,
      "total_charge_susceptibility_at_nu_eV_inv":ward,
      "Gaussian_charge_profile_L2":float(np.dot(QPROFILE,QPROFILE)),
      "wall_time_s":time.perf_counter()-t0,
      "scope":"Exact diagonalization of a small, charge-conserving lattice electron-ion model including phonon feedback and all finite-volume EM vertex corrections, but NOT bulk superconducting Nambu-Dyson phase or real material"}
    if verbose:print(json.dumps({k:v for k,v in row.items() if k!='scope'},indent=2),flush=True)
    return row

if __name__=='__main__':
    arr=[run(3,.055),run(4,.055),run(3,0.)]
    BASE.joinpath('results/r15_exact_ed.json').write_text(json.dumps(arr,indent=2))
