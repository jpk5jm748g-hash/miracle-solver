#!/usr/bin/env python3
"""R10: 3D finite-volume dielectric Poisson Green tensor coupled to full
192x192 parent/wire BdG, fixed-pairing uniqueness check, constrained BCS
charge update, parent Zeeman tests, contact scattering/resolvent sensitivity.
Synthetic dimensionless geometry, not an InAs/Al parameter fit.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import json
from pathlib import Path
from dataclasses import asdict,replace
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import eigh,eigvalsh,svdvals,solve
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from r08_verify import Params,Device,transport,majorana_phs,sx
from r09_verify import poisson_iter,joint_phase_constrained_bcs_poisson,density,wire_site_idxs,gated_bdg

HERE=Path(__file__).resolve().parent

def build_3d_kernel(nx=10,ny=7,nz=5, strength=0.21):
    """7-point, edge-harmonic epsilon 3D Dirichlet finite volume operator.
    Internal points x=0..9, y=0..6, z=0..4. All outer faces Dirichlet;
    top face grounded parent, bottom phase-controlled static gate.
    The 24 wire injections occur at (x=j+1,y=m+2,z=2).
    """
    shape=(nx,ny,nz); count=nx*ny*nz
    def key(x,y,z):return (x*ny+y)*nz+z
    dielectric=lambda x,y,z:2.65+0.07*(y-3)**2+0.09*(z+1)+0.02*x
    harmon=lambda a,b:2*a*b/(a+b)
    rows=[];cols=[];data=[]; rhs=np.zeros(count)
    def gate_boundary(x,y,z):
        if z==-1:
            return 0.095+0.018*np.cos(2*np.pi*(x+1)/(nx+1))+0.009*(y-(ny-1)/2)/ny
        return 0.0
    for x in range(nx):
        for y in range(ny):
            for z in range(nz):
                row=key(x,y,z); ep=dielectric(x,y,z); diag=0.
                for dx,dy,dz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
                    u,v,w=x+dx,y+dy,z+dz
                    if 0<=u<nx and 0<=v<ny and 0<=w<nz:
                        e=harmon(ep,dielectric(u,v,w))
                        rows.append(row);cols.append(key(u,v,w));data.append(-e)
                    else:
                        e=ep  # Dirichlet face coupling, unit cell-edge spacing
                        rhs[row]+=e*gate_boundary(u,v,w)
                    diag+=e
                rows.append(row);cols.append(row);data.append(diag)
    A=coo_matrix((data,(rows,cols)),shape=(count,count)).tocsc()
    wire_ids=[key(j+1,m+2,2) for j in range(8) for m in range(3)]
    assert len(wire_ids)==24 and len(set(wire_ids))==24
    q=np.zeros((count,24))
    for a,id_ in enumerate(wire_ids):q[id_,a]=1.
    lu=splu(A)
    # physical electron potential energy: -e phi_gate + e^2 A^-1 electron charge density.
    sol=lu.solve(q)
    K=strength*sol[wire_ids,:]
    K=(K+K.T)/2
    bg=lu.solve(rhs)
    g=-bg[wire_ids]
    ev=np.linalg.eigvalsh(K)
    rowbound=np.linalg.norm(K,np.inf)
    # rigorous K SPD follows via x^T K x = strength ||A^-1/2 Bx||^2.
    assert ev[0]>0
    assert np.max(np.abs(A-A.T))==0
    # numerical verification of Poisson and projected Green equations
    assert np.linalg.norm(A@sol-q,np.inf)<5e-12
    assert np.linalg.norm(A@bg-rhs,np.inf)<5e-12
    return A,K,g,dict(grid=[nx,ny,nz],source_count=24,grid_count=count,
         dielectric_min=float(dielectric(0,3,0)),
         kernel_strength=strength,min_eigenvalue=float(ev[0]),
         max_eigenvalue=float(ev[-1]),condition_number=float(ev[-1]/ev[0]),
         K_infinity_norm=rowbound,gate_max_abs=float(max(abs(g))),
         max_all_electron_onsite_shift=float(max(abs(g))+rowbound),
         poisson_map_residual=float(np.linalg.norm(A@sol-q,np.inf)),
         boundary_map_residual=float(np.linalg.norm(A@bg-rhs,np.inf)),
         projected_kernel_symmetry=float(np.linalg.norm(K-K.T,np.inf)))

def parent_zeeman_shift(d, dB):
    # parent-only spin Zeeman variation, named controlled parameter, not a B-Tesla conversion
    for j in range(d.p.N):
        for m in range(d.p.M):
            ii=[d.idx(1,j,m,s) for s in range(2)]
            d.h[np.ix_(ii,ii)] += dB*sx
    assert np.linalg.norm(d.h-d.h.conj().T,ord=np.inf)<2e-12

def scattering_sensitivity(H0,H1,d,E=0.08,gamma=.08):
    # same contact matrix W, direct resolvent bound. Conditional on nonsingular M0,M1.
    S0,t0,W=transport(H0,d,energy=E,gamma=gamma)
    S1,t1,W1=transport(H1,d,energy=E,gamma=gamma)
    assert np.linalg.norm(W-W1)==0
    ww=W@W.conj().T
    M0=E*np.eye(len(H0))-H0+1j*ww
    M1=E*np.eye(len(H1))-H1+1j*ww
    m0=float(svdvals(M0)[-1]);m1=float(svdvals(M1)[-1])
    Dh=float(svdvals(H0-H1)[0]);dS=float(svdvals(S0-S1)[0])
    bound=2*np.linalg.norm(W,2)**2*Dh/m0/m1
    assert dS<=bound*(1+1e-7)+1e-10
    return dict(E=E,H_difference_operator_norm=Dh,
      S_difference_operator_norm=dS,certified_resolvent_bound=float(bound),
      M0_smin=m0,M1_smin=m1,satisfied=True)

def solve_case(A,K,gate,p,seam,exchange,parent_B=0):
    d=Device(p,seam=seam,exchange=exchange)
    parent_zeeman_shift(d,parent_B)
    H,v,n,amp,diag=joint_phase_constrained_bcs_poisson(d,K,gate,tol=5e-9,maxit=125)
    assert diag['converged']
    evals=eigvalsh(H,check_finite=False)
    sgap=float(np.min(np.abs(evals)))
    parent_gap=float(np.min(np.abs(eigvalsh(H[np.ix_(d.sc_bdg,d.sc_bdg)]))))
    assert majorana_phs(H)<1e-10
    _,t,W=transport(H,d,energy=0.,gamma=.08)
    assert t['S_unitarity_norm']<1e-10
    return d,H,dict(iterations=diag['iterations'],hartree_residual=diag['hartree_residual'],
       pairing_residual=diag['amplitude_residual'],
       phase_bias_imaginary_residual=diag['phase_constraint_imaginary_anomalous_residual'],
       parent_B_parameter=parent_B,smallest_abs_bdg_energy=sgap,parent_block_gap=parent_gap,
       pairing_amplitude_range=[float(np.min(amp)),float(np.max(amp))],
       max_abs_electrostatic_potential=float(np.max(np.abs(v))),
       max_electron_screening=float(np.max(np.abs(v-gate))),
       local_G_LL=t['G_LL'],nonlocal_G_RL=t['G_RL'],
       S_unitarity_norm=t['S_unitarity_norm'],
       phs_residual=majorana_phs(H)),v

def contact_spectra_exact(H,d,energies,gamma=.08):
    """Lossless 8x8 Cayley reduction of the same exact finite BdG scattering.
    For real E outside spec(H), Q(E)=W^dag (E-H)^-1 W is Hermitian and
    S(E)=(I-iQ)(I+iQ)^-1. This is algebraically identical to the full
    Weidenmueller formula. At an exact eigenenergy use the direct formula.
    """
    _,_,W=transport(H,d,energy=0.,gamma=gamma)
    ee,U=eigh(H,check_finite=False)
    C=U.conj().T@W
    n=W.shape[1];iden=np.eye(n,dtype=complex)
    results=[];worst_compare=0.;maxu=0.
    for ix,E in enumerate(energies):
        if np.min(np.abs(E-ee))<1e-12:
            S,t,_=transport(H,d,energy=float(E),gamma=gamma)
        else:
            Q=C.conj().T@(C/(E-ee)[:,None])
            Q=(Q+Q.conj().T)*0.5
            S=solve(iden+1j*Q,iden-1j*Q,assume_a='gen',check_finite=False)
            def block(la,pa,lb,pb):
                aa=4*la+(0 if pa=='e' else 2)+np.arange(2)
                bb=4*lb+(0 if pb=='e' else 2)+np.arange(2)
                return float(np.sum(np.abs(S[np.ix_(aa,bb)])**2))
            t={'E':float(E), 'G_LL':2-block(0,'e',0,'e')+block(0,'h',0,'e'),
               'G_RL':block(1,'h',0,'e')-block(1,'e',0,'e')}
        t['S_unitarity_norm']=float(np.linalg.norm(S.conj().T@S-iden,2))
        maxu=max(maxu,t['S_unitarity_norm'])
        if ix in (1,len(energies)//2,len(energies)-2):
            Sd,td,_=transport(H,d,energy=float(E),gamma=gamma)
            diff=float(np.linalg.norm(S-Sd,2))
            worst_compare=max(worst_compare,diff)
            assert diff<2e-10, diff
        results.append(t)
    assert maxu<1e-10
    return results,maxu,worst_compare

def main():
    A,K,gate,geom=build_3d_kernel()
    p=Params()
    outputs={'model':'3D Dirichlet dielectric Poisson projection + 192x192 phase-biased parent/wire BdG',
     'physical_scope':'Synthetic dimensionless geometry with BCS-parent mean field, not atomistic or fabricated material data',
     'geometry':geom,'gate':gate.tolist(),'case_data':{},'pointwise_spectra':{},
     'diagnostic_limits':[
        'Both contacts in closed rings are physically near the seam: not independent end-separated Majorana evidence.',
        'Parent-only Zeeman parameter is not a tesla calibration or self-consistent Maxwell/London response.',
        'Finite-temperature constrained BCS/Hartree iterations are checked numerically, not proven globally convergent.',
        'Three-contact Andreev signatures are not topological certification without bulk/length and microscopic locality controls.']}
    cases=[('open',0,False,0.),('ordinary',.42,False,0.),('exchange',.42,True,0.),
        ('ordinary_parentZ',.42,False,.15),('exchange_parentZ',.42,True,.15)]
    built={}
    for name,seam,exchange,B in cases:
        d,H,dt,v=solve_case(A,K,gate,p,seam,exchange,B)
        outputs['case_data'][name]=dt
        built[name]=(d,H,v)
        print(f'[R10 3D] {name}: E1={dt["smallest_abs_bdg_energy"]:.6f} parent gap={dt["parent_block_gap"]:.6f} pair residual={dt["pairing_residual"]:.3e}',flush=True)
    # Fixed-pairing uniqueness / nonexpansivity using 3D K, independently of joint BCS phase constraint.
    d=Device(p,seam=0.0,exchange=False)
    amp=np.full((p.N,p.M),1.058)
    H0,v0,n0,diag0=poisson_iter(d,amp,gate,K,tol=2e-10)
    gate1=gate+0.0025*np.sin(np.linspace(0,2*np.pi,len(gate),endpoint=False))
    H1,v1,n1,diag1=poisson_iter(d,amp,gate1,K,tol=2e-10)
    Ki=np.linalg.inv(K)
    dd=v1-v0;dg=gate1-gate
    outputnorm=float(np.sqrt(dd@Ki@dd));inputnorm=float(np.sqrt(dg@Ki@dg))
    opnorm=float(svdvals(H1-H0)[0]);leveldif=float(np.max(abs(eigvalsh(H1)-eigvalsh(H0))))
    assert diag0['converged'] and diag1['converged']
    assert outputnorm<=inputnorm*(1+1e-10)
    assert np.max(abs(v0-gate)) <= geom['K_infinity_norm']+1e-10
    assert np.max(abs(v1-gate1)) <= geom['K_infinity_norm']+1e-10
    assert leveldif <=opnorm+1e-12
    outputs['gate_test']={'input_K_inverse_norm':inputnorm,'output_K_inverse_norm':outputnorm,
      'nonexpansivity_ratio':outputnorm/inputnorm,
      'potential_bound':geom['K_infinity_norm'],
      'actual_max_screening':float(max(np.max(abs(v0-gate)),np.max(abs(v1-gate1)))),
      'eigenvalue_shift_max':leveldif,'Weyl_operator_bound':opnorm,
      'two_poisson_residuals':[diag0['residual'],diag1['residual']],
      'scattering_resolvent':scattering_sensitivity(H0,H1,d)}
    # Energy-dependent scattering at both lead contacts, same actual BdG matrix.
    energies=np.linspace(-.20,.20,41)
    for name in ['open','ordinary','exchange']:
        d,H,v=built[name]
        t, maxu, comparison=contact_spectra_exact(H,d,energies)
        outputs['pointwise_spectra'][name]={'energy':energies.tolist(),
         'G_LL':[z['G_LL'] for z in t], 'G_RL':[z['G_RL'] for z in t],
         'unitarity_max':maxu, 'direct_formula_comparison_norm':comparison}
        assert outputs['pointwise_spectra'][name]['unitarity_max']<1e-10
    # Gaussian manufacturing event: no claim of infinite-system gap.
    sig=.012; a=.050; N=24
    event_prob=max(0.,1-2*N*np.exp(-a*a/(2*sig*sig)))
    outputs['Gaussian_24_site_union_bound']={'std':sig,'threshold':a,
      'probability_lower_bound':event_prob,
      'event':'max of 24 marginal |zero-mean Gaussian perturbations| <= threshold (arbitrary correlations allowed)'}
    # figures: all are model-calculated, no experimental data.
    fig,axes=plt.subplots(1,2,figsize=(10.5,3.6))
    for name in ['open','ordinary','exchange']:
        s=outputs['pointwise_spectra'][name]
        axes[0].plot(s['energy'],s['G_LL'],label=name)
        axes[1].plot(s['energy'],s['G_RL'],label=name)
    axes[0].set(xlabel='Energy / t',ylabel=r'$G_{LL}$ [$e^2/h$]',title='Local NSN differential conductance')
    axes[1].set(xlabel='Energy / t',ylabel=r'$G_{RL}$ [$e^2/h$]',title='Nonlocal NSN linear-response channel')
    for ax in axes:ax.grid(alpha=.25);ax.legend(fontsize=8)
    fig.tight_layout();fig.savefig(HERE/'figures/r10_transport_3d.pdf');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(10.5,3.6))
    vals=np.array([outputs['case_data'][k]['smallest_abs_bdg_energy'] for k in outputs['case_data']])
    keys=list(outputs['case_data'])
    axes[0].bar(range(len(keys)),vals)
    axes[0].set_xticks(range(len(keys)),keys,rotation=25,ha='right',fontsize=8)
    axes[0].set(ylabel='Smallest |BdG energy| / t',title='Finite-spectrum sensitivity')
    axes[1].plot(np.arange(24),gate,'o-',label='3D gate')
    axes[1].plot(np.arange(24),v0,'o-',label='fixed-pairing screened')
    axes[1].set(xlabel='Wire index (8 x 3)',ylabel='Onsite electron energy / t',title='3D Poisson potential projection')
    axes[1].grid(alpha=.25);axes[1].legend(fontsize=8)
    fig.tight_layout();fig.savefig(HERE/'figures/r10_potential_gap.pdf');plt.close(fig)
    (HERE/'r10_results.json').write_text(json.dumps(outputs,indent=2))
    print('[R10] PASS',json.dumps({'geometry_Kmin':geom['min_eigenvalue'],
        'Kinf':geom['K_infinity_norm'], 'gate_nonexpansivity_ratio':outputnorm/inputnorm,
        'max_scattering_unitarity':max(z['unitarity_max'] for z in outputs['pointwise_spectra'].values()),
        'gaussian_bound':event_prob},indent=2),flush=True)
if __name__=='__main__':main()
