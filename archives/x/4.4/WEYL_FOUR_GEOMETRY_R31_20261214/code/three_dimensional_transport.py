#!/usr/bin/env python3
"""R3 finite-3D Gaussian Chern pump and full-3D iid-disorder driven magnetic packet.

Natural units t=a=hbar=e=1. Derivations are in paper.tex; assertions verify
concrete finite-matrix calculations, not a general full anomaly theorem.
"""
import json, csv, argparse
from pathlib import Path
import numpy as np
from numpy.linalg import eigh, norm
from scipy.sparse import lil_matrix, csr_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.special import erf
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

SX=np.array([[0,1],[1,0]],complex)
SY=np.array([[0,-1j],[1j,0]],complex)
SZ=np.diag([1,-1]).astype(complex)
ID=np.eye(2, dtype=complex)
TX=(SZ-1j*SX)/2
TY=(SZ-1j*SY)/2
TZ=SZ/2


def unit_cell(x,y,z,Ny,Nz):
    return ((x*Ny+y)*Nz+z)


def full3d_twist(Nx,Ny,Nz,thx,thy,V):
    """Same exact two-orbital tight-binding lattice as R1, twists on seams."""
    assert Nx>=2 and Ny>=2 and Nz>=2
    ns=Nx*Ny*Nz
    H=np.zeros((2*ns,2*ns),complex)
    for x in range(Nx):
        for y in range(Ny):
            for z in range(Nz):
                i=2*unit_cell(x,y,z,Ny,Nz)
                H[i:i+2,i:i+2]+=-2*SZ+V[x,y,z]*ID
                for xx,yy,zz,phase,T in [
                    ((x+1)%Nx,y,z,np.exp(1j*thx) if x==Nx-1 else 1.,TX),
                    (x,(y+1)%Ny,z,np.exp(1j*thy) if y==Ny-1 else 1.,TY),
                    (x,y,(z+1)%Nz,1.,TZ)]:
                    j=2*unit_cell(xx,yy,zz,Ny,Nz)
                    block=phase*T
                    H[i:i+2,j:j+2]+=block
                    H[j:j+2,i:i+2]+=block.conj().T
    assert norm(H-H.conj().T)<1e-10
    return H


def chern_from_twists(Nx,Ny,Nz,V,nt=9):
    nocc=Nx*Ny*Nz
    occ=[[None for _ in range(nt)] for _ in range(nt)]
    max_neg=-1e9; min_pos=1e9
    for i in range(nt):
        for j in range(nt):
            h=full3d_twist(Nx,Ny,Nz,2*np.pi*i/nt,2*np.pi*j/nt,V)
            ev,vec=eigh(h)
            max_neg=max(max_neg,ev[nocc-1]);min_pos=min(min_pos,ev[nocc])
            if not (ev[nocc-1]<0<ev[nocc]):
                raise RuntimeError('Fermi-zero gap closed')
            occ[i][j]=vec[:,:nocc]
    Ux=np.empty((nt,nt),complex);Uy=np.empty((nt,nt),complex)
    min_sv=1.
    for i in range(nt):
        for j in range(nt):
            mx=occ[i][j].conj().T@occ[(i+1)%nt][j]
            my=occ[i][j].conj().T@occ[i][(j+1)%nt]
            # stable determinant phase from slogdet (occupied rank can be large)
            xlog, _=np.linalg.slogdet(mx); ylog, _=np.linalg.slogdet(my)
            if abs(xlog)<1e-12 or abs(ylog)<1e-12:
                raise RuntimeError('Overlaps singular, refine twists')
            Ux[i,j]=xlog;Uy[i,j]=ylog
            min_sv=min(min_sv,np.min(np.linalg.svd(mx,compute_uv=False)),np.min(np.linalg.svd(my,compute_uv=False)))
    loops=Ux*np.roll(Uy,-1,axis=0)/(np.roll(Ux,-1,axis=1)*Uy)
    c=-np.angle(loops).sum()/(2*np.pi)   # Berry A=i<u|du>
    return {'chern':float(c),'negative_edge':float(max_neg),'positive_edge':float(min_pos),
            'minimal_boundary_overlap_singular_value':float(min_sv),
            'plaquette_curvature':(-np.angle(loops)).tolist()}


def gaussian_3d_chern_test(out):
    Nx=2;Ny=2;Nz=6; Nt=Nx*Ny*Nz
    delta=1e-3; sigma=0.10; seed=20261113
    rng=np.random.default_rng(seed)
    V=sigma*rng.standard_normal((Nx,Ny,Nz))
    gap=np.sin(np.pi/Nz)
    vdelta=sigma*np.sqrt(2*np.log(2*Nt/delta))
    vmax=float(np.max(np.abs(V)))
    prob_exact=float(erf(gap/(np.sqrt(2)*sigma))**Nt)
    clean=chern_from_twists(Nx,Ny,Nz,np.zeros_like(V),nt=9)
    disorder=chern_from_twists(Nx,Ny,Nz,V,nt=9)
    assert vdelta<gap and vmax<vdelta and prob_exact>=1-delta
    assert abs(clean['chern']-Nz/2)<1e-9,(clean['chern'],Nz/2)
    assert abs(disorder['chern']-Nz/2)<1e-9,disorder['chern']
    assert min(-clean['negative_edge'],clean['positive_edge'])>=gap-1e-10
    assert min(-disorder['negative_edge'],disorder['positive_edge'])>=gap-vmax-1e-10
    extra=[]
    for A,B,C,sig in [(2,2,10,0.04),(3,3,6,0.08)]:
        seed2=20261113+C+A
        rng2=np.random.default_rng(seed2)
        v2=sig*rng2.standard_normal((A,B,C))
        threshold2=sig*np.sqrt(2*np.log(2*A*B*C/delta))
        gap2=np.sin(np.pi/C)
        assert threshold2<gap2 and np.max(abs(v2))<threshold2
        calc2=chern_from_twists(A,B,C,v2,nt=9)
        assert abs(calc2['chern']-C/2)<1e-9
        extra.append({'dimensions':[A,B,C],'sigma':sig,'seed':seed2,
                      'norm':float(np.max(abs(v2))), 'gap':float(gap2),
                      'probability_threshold':float(threshold2),
                      'chern':calc2['chern'],'expected':C/2,
                      'negative_edge':calc2['negative_edge'],'positive_edge':calc2['positive_edge']})
    result={'dimensions':[Nx,Ny,Nz],'sites':Nt,'sigma':sigma,'delta':delta,'seed':seed,
            'clean_half_gap_lower_bound':float(gap),'gaussian_max_threshold':float(vdelta),
            'realized_disorder_operator_norm':vmax,'gaussian_exact_event_probability':prob_exact,
            'random_field_breaks_kz_translation':bool(not np.allclose(V,V[:,:,0,None])),
            'chern_expected':Nz/2,'clean':clean,'fully_3d_iid_gaussian':disorder,
            'independent_geometry_checks':extra}
    with (out/'data'/'three_dimensional_gaussian_chern.json').open('w') as f: json.dump(result,f,indent=2)
    return result


def put_block(M, i,j,T):
    for a in range(2):
        for b in range(2):
            z=T[a,b]
            if z!=0: M[2*i+a,2*j+b]+=z


def magnetic_cylinder_3d(Nx,Ny,Nz,beta,xi,sigma):
    """x-open y/z periodic; uniform x-y flux e^(i beta); actual 3D iid Vxyz."""
    ns=Nx*Ny*Nz; size=2*ns
    core=lil_matrix((size,size),dtype=complex)
    zs=lil_matrix((size,size),dtype=complex)
    for ix in range(Nx):
      x=ix-(Nx-1)//2
      for y in range(Ny):
       for z in range(Nz):
        s=unit_cell(ix,y,z,Ny,Nz)
        put_block(core,s,s,-2*SZ+sigma*xi[ix,y,z]*ID)
        if ix+1<Nx:
            to=unit_cell(ix+1,y,z,Ny,Nz)
            put_block(core,s,to,TX);put_block(core,to,s,TX.conj().T)
        yn=unit_cell(ix,(y+1)%Ny,z,Ny,Nz)
        Ty=np.exp(1j*beta*x)*TY
        put_block(core,s,yn,Ty); put_block(core,yn,s,Ty.conj().T)
        zn=unit_cell(ix,y,(z+1)%Nz,Ny,Nz)
        put_block(zs,s,zn,TZ)
    return core.tocsr(),zs.tocsr()


def gaussian_state(Nx,Ny,Nz,beta,qz):
    xx=np.arange(Nx,dtype=float)-(Nx-1)//2
    gx=np.exp(-.5*beta*xx**2);gx=gx/norm(gx)
    psi=np.zeros(2*Nx*Ny*Nz,complex)
    for ix in range(Nx):
      for y in range(Ny):
       for z in range(Nz):
        s=unit_cell(ix,y,z,Ny,Nz)
        psi[2*s+1]=gx[ix]*np.exp(1j*qz*z)/np.sqrt(Ny*Nz)
    assert abs(norm(psi)-1)<1e-12
    return psi,gx


def magnetic_drive_test(out):
    Nx,Ny,Nz=35,3,8
    beta=0.11;sigma=0.008;delta=1e-3; seed=20261114
    ix_q=6;qz=2*np.pi*ix_q/Nz
    rng=np.random.default_rng(seed)
    xi=rng.standard_normal((Nx,Ny,Nz))
    core,zshift=magnetic_cylinder_3d(Nx,Ny,Nz,beta,xi,sigma)
    clean_core,_=magnetic_cylinder_3d(Nx,Ny,Nz,beta,np.zeros_like(xi),0.)
    z_adj=zshift.getH()
    psi0,gx=gaussian_state(Nx,Ny,Nz,beta,qz)
    w=(gx[:,None,None]**2)*np.ones((1,Ny,Nz))/(Ny*Nz)
    assert abs(w.sum()-1)<1e-12
    s2=float(np.sum(w**2));wstar=float(np.max(w))
    gauss_bound=float(sigma*np.sqrt(1+2*np.sqrt(s2*np.log(1/delta))+2*wstar*np.log(1/delta)))
    vpsi=float(sigma*np.sqrt(np.sum(w*xi**2)))
    assert vpsi<=gauss_bound
    def H(phi,random=True):
        return (core if random else clean_core)+np.exp(1j*phi)*zshift+np.exp(-1j*phi)*z_adj
    def J(phi):
        # Physical one-electron charge-velocity operator j_z=-e v_z,
        # j_z = - dH/dphi in e=a=hbar=1 units.
        return -1j*np.exp(1j*phi)*zshift+1j*np.exp(-1j*phi)*z_adj
    # Gamma_5=-sin(Q_z+phi) is a smooth, periodic, lattice-defined node label.
    # In the present two-node model Gamma_5(qz=-pi/2)=+1 and
    # Gamma_5(qz=+pi/2)=-1. It is NOT a conserved exact chirality.
    shift=lil_matrix(core.shape,dtype=complex)
    for ix in range(Nx):
      for y in range(Ny):
       for z in range(Nz):
        s=unit_cell(ix,y,z,Ny,Nz)
        zn=unit_cell(ix,y,(z+1)%Nz,Ny,Nz)
        put_block(shift,s,zn,ID)
    shift=shift.tocsr();shift_adj=shift.getH()
    Vmatrix=core-clean_core
    def gamma(phi):
        return 0.5j*(np.exp(1j*phi)*shift-np.exp(-1j*phi)*shift_adj)
    def dgamma(phi):
        return -0.5*(np.exp(1j*phi)*shift+np.exp(-1j*phi)*shift_adj)
    # Exact microscopic axial ledger: d<Gamma>/dt = dot(phi)<dGamma/dphi>
    # + i<[V,Gamma]> for any Schrödinger-evolving state, with hbar=1.
    for phi in [0.,.19,.39]:
        assert norm((H(phi,False)@gamma(phi)-gamma(phi)@H(phi,False)).data)<1e-9
    E0=-np.cos(qz)+beta/2
    clean_r=float(norm(H(0,False)@psi0-E0*psi0))
    mag_r=float(norm(H(0,True)@psi0-E0*psi0))
    assert clean_r < .025 and mag_r<=clean_r+vpsi+1e-11
    # Exact phi-independent residual identity, even for full iid V(x,y,z).
    for phi in [-.5,.37,.85]:
        en=-np.cos(qz+phi)+beta/2
        assert abs(norm(H(phi,False)@psi0-en*psi0)-clean_r)<1e-11
        assert abs(norm(H(phi,True)@psi0-en*psi0)-mag_r)<1e-11
        j0=-np.sin(qz+phi)
        assert abs(np.vdot(psi0,J(phi)@psi0).real-j0)<1e-12
        assert norm(J(phi)@psi0-j0*psi0)<1e-11
    rate=.14; tmax=3.0; nsteps=60; dt=tmax/nsteps
    state=psi0.copy(); rows=[]
    def observables(time, u):
        ph=rate*time
        jj=J(ph)
        h=H(ph,True)
        j=float(np.vdot(u,jj@u).real)
        energy=float(np.vdot(u,h@u).real)
        j0=-np.sin(qz+ph)
        eps=time*(clean_r+gauss_bound)
        bound=2*min(1.,eps**2)
        err=abs(j-j0)
        assert err<=bound+2e-9,(time,j,j0,bound)
        G=gamma(ph)
        axial=float(np.vdot(u,G@u).real)
        term_electric=float(rate*np.vdot(u,dgamma(ph)@u).real)
        term_disorder=float((1j*np.vdot(u,Vmatrix@(G@u)-G@(Vmatrix@u))).real)
        return {'time':float(time),'phase':float(ph),'current':j,'reference_current':float(j0),
                'current_error':float(err),'certified_current_error':float(bound),
                'energy':energy,'work_rate_exact_minusE_j':float(-rate*j),
                'axial_expectation':axial, 'axial_electric_term':term_electric,
                'axial_disorder_term':term_disorder,'axial_balance_rhs':term_electric+term_disorder}
    rows.append(observables(0.,state))
    for k in range(nsteps):
        tm=(k+0.5)*dt
        state=expm_multiply((-1j*dt)*H(rate*tm,True),state)
        rows.append(observables((k+1)*dt,state))
    norm_final=float(norm(state))
    assert abs(norm_final-1)<5e-11
    # Exact power equation d<E>/dt = Efield * <jz>; Efield=-rate in units.
    work=float(np.trapezoid([r['work_rate_exact_minusE_j'] for r in rows],dx=dt))
    delta_energy=rows[-1]['energy']-rows[0]['energy']
    assert abs(delta_energy-work)<2e-5,(delta_energy,work)
    axial_diff=np.array([(rows[i+1]['axial_expectation']-rows[i-1]['axial_expectation'])/(2*dt)
                         -rows[i]['axial_balance_rhs'] for i in range(1,nsteps)])
    axial_balance_error=float(np.max(np.abs(axial_diff)))
    assert axial_balance_error<2e-4,axial_balance_error
    # Coarse-to-fine independent time-mesh test: half-step vs full step
    state2=psi0.copy()
    for k in range(nsteps//2):
        mid=(k+0.5)*(2*dt)
        state2=expm_multiply((-1j*2*dt)*H(rate*mid,True),state2)
    mesh_j_err=float(abs(np.vdot(state,J(rate*tmax)@state).real-np.vdot(state2,J(rate*tmax)@state2).real))
    assert mesh_j_err<1e-5,mesh_j_err
    result={'geometry':[Nx,Ny,Nz],'beta':beta,'sigma':sigma,'delta':delta,'seed':seed,
            'qz':float(qz),'phase_rate':rate,'time_max':tmax,'nsteps':nsteps,
            'trial_clean_residual':clean_r,'actual_disorder_residual':mag_r,'weighted_gauss_perturbation':vpsi,
            'weighted_gauss_certified_bound':gauss_bound,'S2':s2,'wstar':wstar,
            'norm_final':norm_final,'energy_change':delta_energy,'work_from_E_dot_j':work,
            'power_ledger_discretization_error':float(abs(delta_energy-work)),
            'axial_balance_fd_error':axial_balance_error,
            'current_mesh_independent_error':mesh_j_err,
            'max_certified_current_error':max(r['certified_current_error'] for r in rows),
            'max_realized_current_error':max(r['current_error'] for r in rows),
            'trace':rows}
    with (out/'data'/'magnetic_driven_3d_gaussian.json').open('w') as f:json.dump(result,f,indent=2)
    with (out/'data'/'magnetic_driven_current.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    return result


def plots(out,pump,drive):
    rows=drive['trace']
    t=np.array([r['time'] for r in rows])
    j=np.array([r['current'] for r in rows]);j0=np.array([r['reference_current'] for r in rows])
    err=np.array([r['current_error'] for r in rows]); bd=np.array([r['certified_current_error'] for r in rows])
    plt.figure(figsize=(6.1,3.8));plt.plot(t,j,label='Exact full-3D iid-disorder evolution',lw=1.9)
    plt.plot(t,j0,ls='--',label='Gaussian magnetic-packet reference',lw=1.4)
    plt.xlabel(r'Time $t/ (\hbar/t_{hop})$');plt.ylabel(r'Charge velocity $j_z/(e t a /\hbar)$')
    plt.title('Peierls electric drive, magnetic lattice, 3D disorder');plt.legend(fontsize=7.6)
    plt.tight_layout();plt.savefig(out/'figures'/'r3_driven_magnetic_current.png',dpi=185);plt.close()
    plt.figure(figsize=(6.1,3.8));plt.plot(t,err,label='Measured full-lattice current deviation',lw=1.8)
    plt.plot(t,bd,'--',label='Simultaneous 99.9% probabilistic bound',lw=1.8)
    plt.xlabel(r'Time $t/ (\hbar/t_{hop})$');plt.ylabel(r'Absolute current deviation (e t a / \hbar)')
    plt.title('Quadratic Duhamel current bound with iid Gaussian Vxyz');plt.legend(fontsize=8)
    plt.tight_layout();plt.savefig(out/'figures'/'r3_current_error_certificate.png',dpi=185);plt.close()
    plt.figure(figsize=(6.1,3.8))
    plt.bar(['Clean', 'Fully 3D iid Gaussian'],[pump['clean']['chern'],pump['fully_3d_iid_gaussian']['chern']])
    plt.axhline(pump['chern_expected'],ls='--',color='gray',label='Exact Chern = Lz/2')
    plt.ylabel(r'Total flux-torus Chern number');plt.title('Finite 3D torus: full disorder retains Hall-pump topology')
    plt.legend(fontsize=8);plt.tight_layout();plt.savefig(out/'figures'/'r3_full_3d_gaussian_chern.png',dpi=185);plt.close()


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--out',default=str(Path(__file__).resolve().parent.parent))
    args=parser.parse_args();out=Path(args.out);(out/'figures').mkdir(exist_ok=True,parents=True)
    (out/'data').mkdir(exist_ok=True,parents=True)
    pump=gaussian_3d_chern_test(out)
    print('FINITE THREE-DIMENSIONAL CHERN:',pump['clean']['chern'],pump['fully_3d_iid_gaussian']['chern'],
          'gap threshold:',pump['clean_half_gap_lower_bound'],'max disorder:',pump['realized_disorder_operator_norm'])
    drive=magnetic_drive_test(out)
    print('DRIVEN CURRENT max err:',drive['max_realized_current_error'],
          'certified:',drive['max_certified_current_error'],
          'power ledger:',drive['power_ledger_discretization_error'],
          'axial ledger:',drive['axial_balance_fd_error'])
    plots(out,pump,drive)
    print('PASS: R3 finite 3D Gaussian topological Hall-pump and driven Peierls current certificates')

if __name__=='__main__': main()
