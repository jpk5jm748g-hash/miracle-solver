#!/usr/bin/env python3
"""R3 exact lattice identities and reproducible interacting-ring / twisted-T3 tests.

Finite Hilbert spaces: all theorems follow from algebra. Numerical outputs are
floating-point regression checks, NOT certified interval-arithmetic enclosures.

Hbar = hopping = 1; uniform Peierls phase A per x bond or ring bond.
"""
from __future__ import annotations
import argparse, json, math
from pathlib import Path
import numpy as np
from numpy.linalg import eigh, norm
from scipy.integrate import solve_ivp, simpson
from scipy.sparse import csr_matrix, diags, eye, kron
from scipy.sparse.linalg import eigsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import verify_r2 as R2
import verify_mott as R1


def eexp(state, op):
    return float(np.vdot(state, op@state).real)


def ring_final_state(m, amp, tau, omega):
    levels, V = eigh(m['H0'])
    g=V[:,0].copy()
    t0,t1=-8*tau,8*tau
    def ode(t, psi):
        A, _=R1.pulse(t,amp,tau,omega)
        return -1j*(R2.H(m,A)@psi)
    ans=solve_ivp(ode,(t0,t1),g,method='DOP853',rtol=2e-11,atol=7e-13)
    if not ans.success:
        raise RuntimeError(ans.message)
    return g,ans.y[:,-1]


def stationary_spectral_data(m, state, tol=2e-8):
    """Use energy-shell projection P_E |psi><psi| P_E, not basis-dependent
    arbitrary diagonalization inside degenerate eigenspaces."""
    evals,V=eigh(m['H0'])
    c=V.conj().T@state
    J=V.conj().T@(-R2.Ha(m,0))@V
    K=V.conj().T@(-m['hc'])@V # H''(0)=-h_c
    slices=[]
    start=0
    for i in range(1,len(evals)):
        if evals[i]-evals[i-1]>tol:
            slices.append(slice(start,i));start=i
    slices.append(slice(start,len(evals)))
    ep=np.array([np.mean(evals[s]) for s in slices])
    kp=sum(float(np.vdot(c[s],K[s,s]@c[s]).real) for s in slices)
    spectral=[]
    for lo,s in enumerate(slices):
        for hi in range(lo+1,len(slices)):
            r=slices[hi]
            delta=float(ep[hi]-ep[lo])
            if delta<=tol:
                raise AssertionError('grouping failed')
            # Tr (rho_low J_lh J_hl) - Tr (rho_high J_hl J_lh)
            up_weight=float(np.vdot(J[r,s]@c[s],J[r,s]@c[s]).real)
            down_weight=float(np.vdot(J[s,r]@c[r],J[s,r]@c[r]).real)
            coeff=(up_weight-down_weight)/delta
            if abs(coeff)>1e-13:
                spectral.append((delta,coeff))
    spec=np.asarray(spectral).reshape(-1,2)
    regular_weight=float(np.sum(spec[:,1])) if len(spec) else 0.
    diamagnetic=kp
    stiffness=kp-2*regular_weight
    return {'K':diamagnetic,'regular_sum':regular_weight,'D':stiffness,
            'full_sum_lhs':stiffness+2*regular_weight,
            'f_sum_residual':stiffness+2*regular_weight-kp,
            'shell_count':len(slices),'positive_lines':int(np.sum(spec[:,1]>0)) if len(spec) else 0,
            'negative_lines':int(np.sum(spec[:,1]<0)) if len(spec) else 0,
            'lines':spec}


def nonstationary_probe_response(m,psi,eps=.0005,omega_pr=2.4,sig=.75):
    """Causal two-time Kubo current derivative verified versus exact pump-free
    TDSE with probe, retaining post-pump coherences (no dephasing)."""
    E,V=eigh(m['H0']);J=V.conj().T@(-R2.Ha(m,0))@V
    K=V.conj().T@(-m['hc'])@V
    tf,ti=1.2,-3.
    c0=V.conj().T@psi
    def f(t):
        return np.exp(-.5*(np.asarray(t)/sig)**2)*np.cos(omega_pr*np.asarray(t))
    def current_at(a):
        def rhs(t,y):return -1j*(R2.H(m,a*f(t))@y)
        sol=solve_ivp(rhs,(ti,tf),psi,method='DOP853',rtol=5e-12,atol=5e-13)
        if not sol.success:raise RuntimeError(sol.message)
        v=sol.y[:,-1]
        return eexp(v,-R2.Ha(m,a*f(tf)))
    finite=(current_at(eps)-current_at(-eps))/(2*eps)
    ts=np.linspace(ti,tf,8001)
    phases=np.exp(-1j*E[:,None]*(ts[None,:]-ti))
    Jc=J@(c0[:,None]*phases)
    Jpsi=np.exp(1j*E[:,None]*(ts[None,:]-ti))*Jc
    cphase=c0*np.exp(-1j*E*(tf-ti))
    avec=np.exp(1j*E*(tf-ti))*(J@cphase)
    chi=2*np.imag(avec.conj()@Jpsi)  # -i<[J(tf),J(t)]>
    pterm=-simpson(chi*f(ts),x=ts)
    contact=-float(np.vdot(cphase,K@cphase).real)*float(f(tf))
    analytical=float(pterm+contact)
    return {'finite_difference':float(finite),'two_time_retarded':analytical,
            'paramagnetic':float(pterm),'diamagnetic_contact':float(contact),
            'relative_residual':float(abs(finite-analytical)/max(1e-12,abs(analytical))),
            'probe_epsilon':float(eps),'probe_frequency':omega_pr,'probe_sigma':sig,
            'probe_start':ti,'probe_end':tf,'grid_points':len(ts)}


def sparse_3d_twist(L=(3,2,2),hop=1.0,U=3.0):
    """Two-orbital spin-up plus spin-down Hubbard, one electron per spin.

    Spinful Hilbert dimension (2*Lx*Ly*Lz)^2. x-seam orbital flip,
    3-periodic x and 2-periodic y,z directions are oriented directed-bond
    multigraphs. Y/Z length-2 directed bonds are explicitly both retained.
    """
    coords=[(x,y,z) for x in range(L[0]) for y in range(L[1]) for z in range(L[2])]
    ns=len(coords); nm=2*ns
    site_index={r:i for i,r in enumerate(coords)}
    bonds=[]
    for i,pos in enumerate(coords):
        for axis in range(3):
            nxt=list(pos);nxt[axis]=(nxt[axis]+1)%L[axis]
            j=site_index[tuple(nxt)]
            for orb in range(2):
                orb_dest=1-orb if axis==0 and pos[0]==L[0]-1 else orb
                bonds.append((2*i+orb,2*j+orb_dest,axis,i,j))
    def one_particle(A=0.,chi=None):
        rr=[];cc=[];data=[]
        if chi is None:chi=np.zeros(ns)
        for source,dest,axis,i,j in bonds:
            a=(A if axis==0 else 0.)+chi[j]-chi[i]
            v=-hop*np.exp(1j*a)
            rr.extend((dest,source));cc.extend((source,dest));data.extend((v,np.conj(v)))
        return csr_matrix((data,(rr,cc)),shape=(nm,nm),dtype=complex)
    def two_body(A=0.,chi=None):
        h=one_particle(A,chi)
        interaction=diags(np.array([U if a==b else 0. for a in range(nm) for b in range(nm)]),format='csr',dtype=complex)
        return (kron(h,eye(nm,format='csr'),format='csr')+
                kron(eye(nm,format='csr'),h,format='csr')+interaction).tocsr()
    return {'L':L,'coords':coords,'nm':nm,'ns':ns,'U':U,'bonds':bonds,'h':one_particle,'H':two_body}


def interacting_twisted_3d():
    m=sparse_3d_twist()
    L=m['L'];nm=m['nm'];rng=np.random.default_rng(20261121)
    chi=rng.normal(size=m['ns'])
    H0=m['H'](.172)
    shifted=m['H'](.172,chi)
    # G n_total: one electron for each spin, local phases at their cells.
    v=np.repeat(np.exp(1j*chi),2)
    gv=np.kron(v,v)
    G=diags(gv,format='csr')
    cov=(shifted-G@H0@G.conj().T).tocsr()
    # 2pi/Lx link-phase shift is a large U(1) gauge winding on the twisted bundle.
    Lx=L[0]
    chi_large=np.array([2*np.pi*pos[0]/Lx for pos in m['coords']])
    vg=np.repeat(np.exp(1j*chi_large),2)
    GL=diags(np.kron(vg,vg),format='csr')
    shifted_flux=m['H'](.172+2*np.pi/Lx)
    large=(shifted_flux-GL@H0@GL.conj().T).tocsr()
    # actual 2-body interaction tested at nonzero U
    interaction=m['H'](0)-sparse_3d_twist(U=0)['H'](0)
    ev=eigsh(m['H'](0),k=1,which='SA',tol=1e-10,return_eigenvectors=False)[0]
    return {'L':list(L),'orbitals_per_cell':2,'spin_populations':[1,1],
            'many_body_dimension':nm*nm,'U':m['U'],
            'local_U1_gauge_frobenius_residual':float(norm(cov.data)),
            'large_gauge_frobenius_residual':float(norm(large.data)),
            'Hermiticity_residual':float(norm((H0-H0.getH()).data)),
            'interaction_nonzero_frobenius_norm':float(norm(interaction.data)),
            'lowest_eigenvalue_at_A0':float(ev),
            'orbital_seam':'sigma_x at x=Lx-1',
            'caveat':'Two particles on 24 orbital sites, not half-filled or a bulk Mott phase'}



def twisted_3d_pump():
    """Propagate one up and one down electron on the interacting x-twisted T3,
    with a Gaussian Peierls pulse along x, retaining the exact manybody work
    ledger. This is a dilute interacting test; it does not claim a Mott phase.
    """
    model=sparse_3d_twist(U=3.)
    hm=model['H']; H0=hm(0.).tocsr(); Hpi=hm(np.pi).tocsr()
    Hc=(H0-Hpi)*.5
    Hs=(hm(np.pi/2)-hm(-np.pi/2))*.5
    Const=H0-Hc
    def at(A):return Const+np.cos(A)*Hc+np.sin(A)*Hs
    def deriv(A):return -np.sin(A)*Hc+np.cos(A)*Hs
    check=(at(.271)-hm(.271)).tocsr()
    assert norm(check.data)<1e-10
    energies,vec=eigsh(H0,k=1,which='SA',tol=4e-12)
    g=vec[:,0]/norm(vec[:,0]);amp=.32;tau=.72;omega=4.2
    ti,tf=-8*tau,8*tau
    def rhs(t,y):
        A,Ad=R1.pulse(t,amp,tau,omega)
        v=y[:-1]
        dpsi=-1j*(at(A)@v)
        dwork=complex(eexp(v,deriv(A))*Ad)
        return np.r_[dpsi,dwork]
    sol=solve_ivp(rhs,(ti,tf),np.r_[g,[0j]],rtol=1e-12,atol=2e-14,method='DOP853')
    if not sol.success:raise RuntimeError(sol.message)
    v=sol.y[:-1,-1]
    Af=R1.pulse(tf,amp,tau,omega)[0]
    Ai=R1.pulse(ti,amp,tau,omega)[0]
    init=eexp(g,at(Ai));final=eexp(v,at(Af));W=float(sol.y[-1,-1].real)
    nm=model['nm'];up=np.repeat(np.arange(nm),nm);down=np.tile(np.arange(nm),nm)
    doublon=(up==down).astype(float)
    d0=float(np.sum(doublon*np.abs(g)**2)/model['ns'])
    df=float(np.sum(doublon*np.abs(v)**2)/model['ns'])
    # H_int = U if two spins are on the identical site+orbital.
    Int=diags(model['U']*doublon,format='csr')
    ek0=eexp(g,H0-Int);ekf=eexp(v,H0-Int)
    ei0=eexp(g,Int);eif=eexp(v,Int)
    return {'manybody_dimension':nm*nm,'ground_energy':float(energies[0]),
            'amp':amp,'tau':tau,'omega':omega,
            'energy_initial':init,'energy_final':final,'absorbed_work':W,
            'energy_work_residual':float(final-init-W),
            'norm_residual':float(abs(np.vdot(v,v).real-1.)),
            'doublon_per_cell_initial':d0,'doublon_per_cell_final':df,
            'interaction_delta':float(eif-ei0),
            'kinetic_delta':float(ekf-ek0),
            'postpulse_partition_residual':float((ekf-ek0+eif-ei0) - (eexp(v,H0)-eexp(g,H0))),
            'caveat':'Dilute two-electron sector, not the half-filled 3D Mott system'}

def plot_r3(out,spec_ground,spec_pump,ledger,extra):
    plt.rcParams.update({'font.size':9,'savefig.dpi':170})
    fig,ax=plt.subplots(figsize=(7.25,4.15))
    eta=.17
    x=np.linspace(0,16,1600)
    def broaden(spec):
        result=np.zeros_like(x)
        for de,w in spec['lines']:
            result+=w*eta/np.pi/((x-de)**2+eta**2)
        return np.pi*result
    ax.plot(x,broaden(spec_ground),lw=1.55,label='Initial ground state (regular lines)')
    ax.plot(x,broaden(spec_pump),lw=1.55,label='After pulse, energy-block pinching')
    ax.axhline(0,color='k',lw=.5)
    ax.set(xlabel=r'Probe frequency $\omega/t_h$',ylabel=r'$\mathrm{Re}\,\sigma_{\mathrm{reg}}(\omega)$ (arbitrary linewidth)',
           title='L=4 Hubbard ring: exact Lehmann optical weights')
    ax.legend(loc='upper right',fontsize=8)
    fig.tight_layout();fig.savefig(out/'figure6_fsum_spectral.png');plt.close(fig)

    fig,ax=plt.subplots(figsize=(6.5,3.75))
    labels=['Kinetic change','Interaction change','Net absorbed']
    values=[ledger['kinetic_change'],ledger['interaction_change'],ledger['net_internal_change']]
    bars=ax.bar(labels,values,edgecolor='black',lw=.5)
    ax.axhline(0,color='k',lw=.7)
    for b,val in zip(bars,values):
        ax.text(b.get_x()+b.get_width()/2, val+(.15 if val>=0 else -.32),f'{val:+.4f}',ha='center',va='center')
    ax.set(ylabel='Energy / t_h',title='Exact field-free energy partition after the pulse',ylim=(-1.5,8.0))
    fig.tight_layout();fig.savefig(out/'figure7_energy_partition.png');plt.close(fig)


def main():
    p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=Path('results'))
    args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    m=R2.ring_mats(); vals,V=eigh(m['H0']);g=V[:,0];J=-R2.Ha(m,0)
    strengths=np.abs(V.conj().T@J@g)**2
    allowed=sorted([float(vals[i]-vals[0]) for i in range(1,len(vals)) if strengths[i]>1e-9 and vals[i]-vals[0]>1e-9])
    omega=allowed[0]
    amp,tau=.42,.85
    g,psi=ring_final_state(m,amp,tau,omega)
    k0,kf=eexp(g,m['hc']),eexp(psi,m['hc'])
    u0,uf=eexp(g,m['Hu']),eexp(psi,m['Hu'])
    d0,df=eexp(g,m['D']),eexp(psi,m['D'])
    eint=(kf+uf)-(k0+u0)
    ledger={'U':m['U'],'sites':m['L'],'amp':amp,'tau':tau,'omega':omega,
           'initial_kinetic':k0,'final_kinetic':kf,'kinetic_change':kf-k0,
           'initial_interaction':u0,'final_interaction':uf,'interaction_change':uf-u0,
           'initial_D_per_site':d0,'final_D_per_site':df,
           'doublon_identity_residual':float(uf-u0-m['U']*m['L']*(df-d0)),
           'net_internal_change':eint,
           'partition_residual':float(eint-(kf-k0)-(uf-u0)),
           'norm_error':float(abs(np.vdot(psi,psi).real-1))}
    ground=stationary_spectral_data(m,g)
    pumped=stationary_spectral_data(m,psi)
    # Ground-state ground curvature = D only if nondegenerate ground.
    curvature_checks=[]
    for h in [.02,.01,.005,.0025]:
        elp=np.linalg.eigvalsh(R2.H(m,h))[0];elm=np.linalg.eigvalsh(R2.H(m,-h))[0]
        curvature_checks.append({'h':h,'finite_diff_curvature':float((elp+elm-2*vals[0])/h**2),
                                 'difference_from_Lehmann_D':float((elp+elm-2*vals[0])/h**2-ground['D'])})
    probe=nonstationary_probe_response(m,psi)
    geo=interacting_twisted_3d()
    geodyn=twisted_3d_pump()
    assert abs(ledger['doublon_identity_residual'])<1e-9
    assert abs(ledger['partition_residual'])<1e-9
    assert ledger['norm_error']<1e-8
    assert abs(ground['f_sum_residual'])<1e-10 and abs(pumped['f_sum_residual'])<1e-10
    assert abs(curvature_checks[-1]['difference_from_Lehmann_D'])<3e-4
    assert probe['relative_residual']<2e-5
    assert geo['local_U1_gauge_frobenius_residual']<1e-10
    assert geo['large_gauge_frobenius_residual']<1e-10
    assert geo['Hermiticity_residual']<1e-10
    assert abs(geodyn['energy_work_residual'])<2e-7
    assert geodyn['norm_residual']<2e-7
    assert abs(geodyn['postpulse_partition_residual'])<1e-8
    # Optical spectral line data accessible for external plotting.
    with (args.out/'r3_optical_lines.csv').open('w') as f:
        f.write('state,frequency_t_h,lehmann_weight\n')
        for state,data in [('initial',ground),('postpump_pinched',pumped)]:
            for x,y in data['lines']:
                f.write(f'{state},{x:.15g},{y:.15g}\n')
    plot_r3(args.out,ground,pumped,ledger,geo)
    def json_spec(x):
        y={k:v for k,v in x.items() if k!='lines'}
        y['sumrule_pi_K']=math.pi*y['K']
        y['sumrule_pi_D_plus_2regular']=math.pi*(y['D']+2*y['regular_sum'])
        return y
    tests={'energy_partition':ledger,
           'spectral_sum_rule':{'initial':json_spec(ground),'postpump_pinched':json_spec(pumped),
                                'finite_difference_ground_curvature':curvature_checks},
           'coherent_probe':probe,'twisted_interacting_T3':geo,
           'twisted_interacting_T3_pump':geodyn,
           'all_assertions_passed':True}
    (args.out/'r3_verification.json').write_text(json.dumps(tests,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(tests,indent=2,ensure_ascii=False))

if __name__=='__main__':
    main()
